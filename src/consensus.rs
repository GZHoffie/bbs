use crate::cmdline::*;
use crate::markov_chain::*;

use std::collections::HashMap;
use std::fs::File;
use std::io::{self, BufRead, BufReader, BufWriter, Write};
use std::sync::{mpsc, Arc};
use std::thread;

pub fn consensus(args: Cli) -> Result<(), String> {
    let num_threads = args.threads.unwrap_or_else(|| {
        thread::available_parallelism()
            .map(|n| n.get())
            .unwrap_or(1)
    });

    let kmc = Arc::new(
        KMarkovChain::new(
            args.k_min as usize,
            args.k_max as usize,
            args.beam_width as usize,
            args.alpha,
            !args.single_sided,
            args.debug,
        )
        .with_k_pass_ratio(args.k_pass_ratio)
        .with_confidence_temp(args.confidence_temp),
    );

    // Create output writer once across all input files so later files do not overwrite earlier ones.
    let mut csv_writer = match &args.output_path {
        Some(path) => {
            let file = File::create(path)
                .map_err(|e| format!("Failed to create output file '{}': {}", path, e))?;
            let mut w = BufWriter::new(file);
            writeln!(w, "read_id,reconstruction_result,k,path_weight,confidence")
                .map_err(|e| format!("Failed to write header to '{}': {}", path, e))?;
            Some(w)
        }
        None => None,
    };

    let mut read_id: usize = 1;
    let format = args.format.to_lowercase();

    match format.as_str() {
        "microsoft" => {
            for path in &args.files {
                let file = File::open(path)
                    .map_err(|e| format!("Failed to open '{}': {}", path, e))?;
                let lines = BufReader::new(file).lines();
                let cluster_iter = MicrosoftClusterIter::new(
                    path.clone(),
                    lines,
                    args.separator.clone(),
                    args.num_reads,
                );
                let broken_pipe = run_pipeline(
                    kmc.clone(),
                    cluster_iter,
                    args.length,
                    num_threads,
                    &mut csv_writer,
                    &mut read_id,
                )?;
                if broken_pipe {
                    break;
                }
            }
        }
        "dna_storage_toolkit" => {
            for path in &args.files {
                let file = File::open(path)
                    .map_err(|e| format!("Failed to open '{}': {}", path, e))?;
                let lines = BufReader::new(file).lines();
                let cluster_iter =
                    ToolkitClusterIter::new(path.clone(), lines, args.num_reads)?;
                let broken_pipe = run_pipeline(
                    kmc.clone(),
                    cluster_iter,
                    args.length,
                    num_threads,
                    &mut csv_writer,
                    &mut read_id,
                )?;
                if broken_pipe {
                    break;
                }
            }
        }
        _ => {
            return Err(format!(
                "Unsupported input format '{}'. Currently supports 'microsoft' and 'dna_storage_toolkit'.",
                args.format
            ));
        }
    }

    if let Some(w) = &mut csv_writer {
        w.flush()
            .map_err(|e| format!("Failed to flush output file: {}", e))?;
    }

    Ok(())
}

/// A cluster item: either a non-empty cluster (Some) or an empty cluster placeholder (None).
type ClusterItem = Option<Vec<String>>;

/// Result for a single cluster: (sequence, k, path_weight, confidence).
type ClusterResult = Option<(String, usize, f64, f64)>;

/// Returns `Ok(true)` if stdout closed early with `BrokenPipe`, `Ok(false)` on normal completion.
fn run_pipeline(
    kmc: Arc<KMarkovChain>,
    clusters: impl Iterator<Item = Result<ClusterItem, String>> + Send + 'static,
    length: usize,
    num_threads: usize,
    csv_writer: &mut Option<BufWriter<File>>,
    read_id: &mut usize,
) -> Result<bool, String> {
    let buffer = num_threads * 2;
    let (work_tx, work_rx) = mpsc::sync_channel::<(usize, ClusterItem)>(buffer);
    let (result_tx, result_rx) = mpsc::channel::<(usize, ClusterResult)>();

    let work_rx = Arc::new(std::sync::Mutex::new(work_rx));

    let workers: Vec<_> = (0..num_threads)
        .map(|_| {
            let work_rx = work_rx.clone();
            let result_tx = result_tx.clone();
            let kmc = kmc.clone();
            thread::spawn(move || loop {
                let item = match work_rx.lock() {
                    Ok(guard) => guard.recv(),
                    Err(_) => break,
                };
                match item {
                    Ok((idx, Some(reads))) => {
                        let (seq, k, weight, confidence) = kmc.find_consensus(length, &reads);
                        if result_tx
                            .send((idx, Some((seq, k, weight, confidence))))
                            .is_err()
                        {
                            break;
                        }
                    }
                    Ok((idx, None)) => {
                        if result_tx.send((idx, None)).is_err() {
                            break;
                        }
                    }
                    Err(_) => break,
                }
            })
        })
        .collect();

    drop(result_tx);
    drop(work_rx);

    let reader = thread::spawn(move || -> Result<(), String> {
        for (idx, item) in clusters.enumerate() {
            let cluster = item?;
            if work_tx.send((idx, cluster)).is_err() {
                break;
            }
        }
        Ok(())
    });

    let mut next_idx: usize = 0;
    let mut out_of_order: HashMap<usize, ClusterResult> = HashMap::new();
    let stdout = io::stdout();
    let mut stdout_writer = BufWriter::new(stdout.lock());
    let mut broken_pipe = false;
    let mut write_err: Option<String> = None;

    'outer: for (idx, result) in result_rx {
        out_of_order.insert(idx, result);
        while let Some(r) = out_of_order.remove(&next_idx) {
            let res = match r {
                Some((ref seq, k, weight, confidence)) => {
                    if let Some(w) = csv_writer {
                        writeln!(
                            w,
                            "{},{},{},{:.4},{:.6}",
                            *read_id, seq, k, weight, confidence
                        )
                    } else {
                        if confidence == 0.0 {
                            let _ = writeln!(
                                io::stderr(),
                                "Warning: cluster {} did not reach both ends (confidence 0.0); output may be partial or empty.",
                                *read_id
                            );
                        }
                        writeln!(stdout_writer, "{}", seq)
                    }
                }
                None => {
                    if let Some(w) = csv_writer {
                        writeln!(w, "{},,0,0.0000,0.000000", *read_id)
                    } else {
                        writeln!(stdout_writer)
                    }
                }
            };

            *read_id += 1;
            next_idx += 1;

            if let Err(e) = res {
                if e.kind() == io::ErrorKind::BrokenPipe {
                    broken_pipe = true;
                } else {
                    write_err = Some(format!("Failed to write output: {}", e));
                }
                break 'outer;
            }
        }
    }

    if !broken_pipe
        && write_err.is_none()
        && csv_writer.is_none()
        && let Err(e) = stdout_writer.flush()
    {
        if e.kind() == io::ErrorKind::BrokenPipe {
            broken_pipe = true;
        } else {
            write_err = Some(format!("Failed to flush stdout: {}", e));
        }
    }

    let reader_res = reader
        .join()
        .map_err(|_| "Reader thread panicked unexpectedly.".to_string())?;
    for w in workers {
        let _ = w.join();
    }

    if let Some(err) = write_err {
        return Err(err);
    }
    if !broken_pipe {
        reader_res?;
    }

    Ok(broken_pipe)
}

/// Iterator for `dna_storage_toolkit` format with line-accurate error reporting
/// and tolerance for blank lines inside clusters.
struct ToolkitClusterIter {
    path: String,
    lines: io::Lines<BufReader<File>>,
    line_num: usize,
    remaining_clusters: usize,
    num_reads_limit: Option<usize>,
    failed: bool,
}

impl ToolkitClusterIter {
    fn new(
        path: String,
        mut lines: io::Lines<BufReader<File>>,
        num_reads_limit: Option<usize>,
    ) -> Result<Self, String> {
        let mut line_num = 0usize;
        let first_line = loop {
            match lines.next() {
                None => {
                    return Err(format!(
                        "{}:{}: Missing number of clusters header.",
                        path, line_num
                    ));
                }
                Some(Err(e)) => {
                    line_num += 1;
                    return Err(format!("{}:{}: IO error: {}", path, line_num, e));
                }
                Some(Ok(l)) => {
                    line_num += 1;
                    let t = l.trim();
                    if !t.is_empty() {
                        break t.to_string();
                    }
                }
            }
        };

        let num_clusters: usize = first_line.parse().map_err(|e| {
            format!(
                "{}:{}: Invalid number of clusters '{}': {}",
                path, line_num, first_line, e
            )
        })?;

        Ok(Self {
            path,
            lines,
            line_num,
            remaining_clusters: num_clusters,
            num_reads_limit,
            failed: false,
        })
    }
}

impl Iterator for ToolkitClusterIter {
    type Item = Result<ClusterItem, String>;

    fn next(&mut self) -> Option<Self::Item> {
        if self.failed || self.remaining_clusters == 0 {
            return None;
        }
        self.remaining_clusters -= 1;

        let count_line = loop {
            match self.lines.next() {
                None => {
                    self.failed = true;
                    return Some(Err(format!(
                        "{}:{}: Unexpected end of file while reading cluster read count.",
                        self.path, self.line_num
                    )));
                }
                Some(Err(e)) => {
                    self.line_num += 1;
                    self.failed = true;
                    return Some(Err(format!(
                        "{}:{}: IO error: {}",
                        self.path, self.line_num, e
                    )));
                }
                Some(Ok(l)) => {
                    self.line_num += 1;
                    let t = l.trim();
                    if !t.is_empty() {
                        break t.to_string();
                    }
                }
            }
        };

        let n_reads: usize = match count_line.parse() {
            Ok(n) => n,
            Err(e) => {
                self.failed = true;
                return Some(Err(format!(
                    "{}:{}: Invalid read count '{}': {}",
                    self.path, self.line_num, count_line, e
                )));
            }
        };

        let mut reads = Vec::new();
        while reads.len() < n_reads {
            match self.lines.next() {
                None => {
                    self.failed = true;
                    return Some(Err(format!(
                        "{}:{}: Unexpected end of file while reading cluster reads (expected {}, got {}).",
                        self.path,
                        self.line_num,
                        n_reads,
                        reads.len()
                    )));
                }
                Some(Err(e)) => {
                    self.line_num += 1;
                    self.failed = true;
                    return Some(Err(format!(
                        "{}:{}: IO error: {}",
                        self.path, self.line_num, e
                    )));
                }
                Some(Ok(l)) => {
                    self.line_num += 1;
                    let t = l.trim();
                    if t.is_empty() {
                        continue;
                    }
                    let mut parts = t.splitn(2, ',');
                    let read = parts.next().unwrap_or("").trim().to_string();
                    if parts.next().is_none() {
                        self.failed = true;
                        return Some(Err(format!(
                            "{}:{}: Malformed read line (expected 'read,qscore').",
                            self.path, self.line_num
                        )));
                    }
                    reads.push(read);
                }
            }
        }

        if let Some(limit) = self.num_reads_limit {
            reads.truncate(limit);
        }

        if reads.is_empty() {
            Some(Ok(None))
        } else {
            Some(Ok(Some(reads)))
        }
    }
}

/// Iterator that yields one `ClusterItem` per cluster boundary in Microsoft format.
struct MicrosoftClusterIter {
    path: String,
    lines: io::Lines<BufReader<File>>,
    line_num: usize,
    separator: String,
    num_reads_limit: Option<usize>,
    pending: Option<Vec<String>>,
    first_cluster: bool,
    done: bool,
}

impl MicrosoftClusterIter {
    fn new(
        path: String,
        lines: io::Lines<BufReader<File>>,
        separator: String,
        num_reads_limit: Option<usize>,
    ) -> Self {
        Self {
            path,
            lines,
            line_num: 0,
            separator,
            num_reads_limit,
            pending: None,
            first_cluster: true,
            done: false,
        }
    }
}

impl Iterator for MicrosoftClusterIter {
    type Item = Result<ClusterItem, String>;

    fn next(&mut self) -> Option<Self::Item> {
        if self.done {
            return None;
        }

        let mut current: Vec<String> = self.pending.take().unwrap_or_default();

        loop {
            match self.lines.next() {
                None => {
                    self.done = true;
                    if current.is_empty() {
                        return None;
                    }
                    if let Some(limit) = self.num_reads_limit {
                        current.truncate(limit);
                    }
                    return Some(Ok(Some(current)));
                }
                Some(Err(e)) => {
                    self.line_num += 1;
                    self.done = true;
                    return Some(Err(format!(
                        "{}:{}: IO error: {}",
                        self.path, self.line_num, e
                    )));
                }
                Some(Ok(line)) => {
                    self.line_num += 1;
                    if line.trim_start().starts_with(self.separator.as_str()) {
                        if self.first_cluster {
                            self.first_cluster = false;
                        } else if current.is_empty() {
                            return Some(Ok(None));
                        } else {
                            if let Some(limit) = self.num_reads_limit {
                                current.truncate(limit);
                            }
                            return Some(Ok(Some(current)));
                        }
                    } else {
                        let t = line.trim().to_string();
                        if !t.is_empty() {
                            current.push(t);
                        }
                        self.first_cluster = false;
                    }
                }
            }
        }
    }
}