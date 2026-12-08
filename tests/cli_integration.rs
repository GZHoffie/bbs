use std::fs;
use std::io::{BufRead, BufReader};
use std::path::PathBuf;
use std::process::{Command, Stdio};
use std::sync::atomic::{AtomicUsize, Ordering};
use std::time::{Duration, Instant};

static COUNTER: AtomicUsize = AtomicUsize::new(0);

struct TempFile(PathBuf);

impl TempFile {
    fn new(name: &str, content: &str) -> Self {
        let id = COUNTER.fetch_add(1, Ordering::Relaxed);
        let path = std::env::temp_dir().join(format!(
            "bbs_test_{}_{}_{}",
            std::process::id(),
            id,
            name
        ));
        fs::write(&path, content).expect("failed to write temp file");
        Self(path)
    }

    fn empty_path(name: &str) -> Self {
        let id = COUNTER.fetch_add(1, Ordering::Relaxed);
        let path = std::env::temp_dir().join(format!(
            "bbs_test_{}_{}_{}",
            std::process::id(),
            id,
            name
        ));
        Self(path)
    }

    fn path_str(&self) -> &str {
        self.0.to_str().expect("temp path should be valid UTF-8")
    }
}

impl Drop for TempFile {
    fn drop(&mut self) {
        let _ = fs::remove_file(&self.0);
    }
}

fn bbs_bin() -> &'static str {
    env!("CARGO_BIN_EXE_bbs")
}

#[test]
fn multi_file_csv_does_not_overwrite_and_preserves_read_ids() {
    let s1 = "ACGTCTGAAGCTTAGCGATCGTAGCTAACC";
    let s2 = "TGCATGCAATCGGCTAGCTAACGTACGTAC";

    let f1 = TempFile::new("f1.txt", &format!("===\n{s1}\n{s1}\n{s1}\n"));
    let f2 = TempFile::new("f2.txt", &format!("===\n{s2}\n{s2}\n{s2}\n"));
    let out = TempFile::empty_path("multi.csv");

    let status = Command::new(bbs_bin())
        .args([f1.path_str(), f2.path_str(), "-l", "30", "-o", out.path_str()])
        .status()
        .expect("failed to execute bbs");
    assert!(status.success());

    let csv = fs::read_to_string(&out.0).expect("failed to read output csv");
    let lines: Vec<&str> = csv.lines().collect();
    assert_eq!(lines.len(), 3, "expected header + 2 rows, got: {:?}", lines);
    assert_eq!(lines[0], "read_id,reconstruction_result,k,path_weight,confidence");
    assert!(lines[1].starts_with(&format!("1,{s1},")));
    assert!(lines[2].starts_with(&format!("2,{s2},")));
}

#[test]
fn empty_cluster_writes_csv_row_without_shifting_read_ids() {
    let s1 = "ACGTCTGAAGCTTAGCGATCGTAGCTAACC";
    let s2 = "TGCATGCAATCGGCTAGCTAACGTACGTAC";
    // Consecutive "===" separators create an empty middle cluster (read_id 2).
    let input = TempFile::new(
        "empty_cluster.txt",
        &format!("===\n{s1}\n{s1}\n===\n===\n{s2}\n{s2}\n"),
    );
    let out = TempFile::empty_path("empty_cluster.csv");

    let status = Command::new(bbs_bin())
        .args([input.path_str(), "-l", "30", "-o", out.path_str()])
        .status()
        .expect("failed to execute bbs");
    assert!(status.success());

    let csv = fs::read_to_string(&out.0).expect("failed to read output csv");
    let lines: Vec<&str> = csv.lines().collect();
    assert_eq!(lines.len(), 4, "expected header + 3 rows, got: {:?}", lines);
    assert!(lines[1].starts_with(&format!("1,{s1},")));
    assert_eq!(lines[2], "2,,0,0.0000,0.000000");
    assert!(lines[3].starts_with(&format!("3,{s2},")));
}

#[test]
fn dna_storage_toolkit_handles_blank_lines_and_num_reads_limit() {
    let s1 = "ACGTCTGAAGCTTAGCGATCGTAGCTAACC";
    let s2 = "TGCATGCAATCGGCTAGCTAACGTACGTAC";
    let q = "I".repeat(30);
    let content = format!(
        "2\n\n3\n{s1},{q}\n\n{s1},{q}\n{s1},{q}\n\n2\n{s2},{q}\n{s2},{q}\n"
    );
    let input = TempFile::new("toolkit.txt", &content);

    let output = Command::new(bbs_bin())
        .args([
            input.path_str(),
            "--format",
            "dna_storage_toolkit",
            "-l",
            "30",
            "-n",
            "2",
        ])
        .output()
        .expect("failed to execute bbs");
    assert!(
        output.status.success(),
        "stderr: {}",
        String::from_utf8_lossy(&output.stderr)
    );

    let stdout = String::from_utf8_lossy(&output.stdout);
    let lines: Vec<&str> = stdout.lines().collect();
    assert_eq!(lines, vec![s1, s2]);
}

#[test]
fn microsoft_format_supports_num_reads_limit() {
    let s1 = "ACGTCTGAAGCTTAGCGATCGTAGCTAACC";
    let junk = "A".repeat(30);
    // First 2 reads are clean; 3rd read is junk. With -n 2, junk is ignored.
    let input = TempFile::new("ms_limit.txt", &format!("===\n{s1}\n{s1}\n{junk}\n"));

    let output = Command::new(bbs_bin())
        .args([
            input.path_str(),
            "-l",
            "30",
            "-n",
            "2",
            "--k-pass-ratio",
            "1.0",
        ])
        .output()
        .expect("failed to execute bbs");
    assert!(output.status.success());
    assert_eq!(String::from_utf8_lossy(&output.stdout).trim(), s1);
}

#[test]
fn invalid_cli_arguments_return_clean_errors_without_panicking() {
    let dummy = TempFile::new("dummy.txt", "===\nACGTACGTACGT\n");
    let cases: Vec<Vec<&str>> = vec![
        vec![dummy.path_str(), "-t", "0"],
        vec![dummy.path_str(), "-k", "0"],
        vec![dummy.path_str(), "-K", "63"],
        vec![dummy.path_str(), "-k", "10", "-K", "5"],
        vec![dummy.path_str(), "--format", "bogus"],
        vec![dummy.path_str(), "--k-pass-ratio", "0"],
        vec![dummy.path_str(), "--k-pass-ratio", "1.5"],
        vec![dummy.path_str(), "--confidence-temp", "0"],
        vec!["nonexistent_file_xyz_12345.txt"],
    ];

    for args in cases {
        let output = Command::new(bbs_bin())
            .args(&args)
            .output()
            .expect("failed to execute bbs");
        assert!(
            !output.status.success(),
            "expected failure for args {:?}",
            args
        );
        let stderr = String::from_utf8_lossy(&output.stderr);
        assert!(
            !stderr.contains("panicked at"),
            "panicked on args {:?}: {}",
            args,
            stderr
        );
    }
}

#[test]
fn truncated_toolkit_file_reports_line_error_without_panicking() {
    // Claims 2 clusters, first cluster claims 3 reads, but file ends after 1 read.
    let input = TempFile::new("truncated.txt", "2\n3\nACGTACGT,IIIIIIII\n");
    let output = Command::new(bbs_bin())
        .args([input.path_str(), "--format", "dna_storage_toolkit", "-l", "8"])
        .output()
        .expect("failed to execute bbs");

    assert!(!output.status.success());
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(!stderr.contains("panicked at"), "panicked: {}", stderr);
    assert!(
        stderr.contains("Unexpected end of file"),
        "expected EOF message with file:line, got: {}",
        stderr
    );
}

#[test]
fn closed_pipe_exits_without_hanging() {
    // 1,000 clusters of 80 nt (~81 KB stdout) exceeds OS pipe buffers on both Windows and Linux,
    // ensuring BrokenPipe is triggered when the consumer closes stdout after 1 line.
    let seq = "ACGTCTGAAGCTTAGCGATCGTAGCTAACCGTTAGCGATCACGTCTGAAGCTTAGCGATCGTAGCTAACCGTTAGCGATC";
    let mut content = String::new();
    for _ in 0..1000 {
        content.push_str(&format!("===\n{seq}\n"));
    }
    let input = TempFile::new("pipe.txt", &content);

    let mut child = Command::new(bbs_bin())
        .args([input.path_str(), "-l", "80", "-t", "1"])
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .expect("failed to spawn bbs");

    let stdout = child.stdout.take().expect("stdout was piped");
    let mut reader = BufReader::new(stdout);
    let mut first_line = String::new();
    reader
        .read_line(&mut first_line)
        .expect("failed to read first line");
    assert_eq!(first_line.trim(), seq);
    drop(reader);

    let deadline = Instant::now() + Duration::from_secs(15);
    let status = loop {
        if let Some(status) = child.try_wait().expect("failed to poll child") {
            break status;
        }
        if Instant::now() >= deadline {
            let _ = child.kill();
            let _ = child.wait();
            panic!("bbs hung after stdout pipe was closed");
        }
        std::thread::sleep(Duration::from_millis(20));
    };

    assert!(
        status.success(),
        "expected clean exit on closed pipe, got {:?}",
        status
    );
}

#[test]
fn format_flag_is_case_insensitive() {
    let seq = "ACGTCTGAAGCTTAGCGATCGTAGCTAACC";
    let input = TempFile::new("upper_fmt.txt", &format!("===\n{seq}\n{seq}\n"));

    let output = Command::new(bbs_bin())
        .args([input.path_str(), "--format", "Microsoft", "-l", "30"])
        .output()
        .expect("failed to execute bbs");
    assert!(
        output.status.success(),
        "stderr: {}",
        String::from_utf8_lossy(&output.stderr)
    );
    assert_eq!(String::from_utf8_lossy(&output.stdout).trim(), seq);
}

#[test]
fn huge_read_count_in_toolkit_does_not_panic() {
    let input = TempFile::new("huge_count.txt", "1\n999999999999999999\nACGTACGT,IIIIIIII\n");
    let output = Command::new(bbs_bin())
        .args([input.path_str(), "--format", "dna_storage_toolkit", "-l", "8"])
        .output()
        .expect("failed to execute bbs");

    assert!(!output.status.success());
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(!stderr.contains("panicked at"), "panicked: {}", stderr);
    assert!(!stderr.contains("capacity overflow"), "overflowed: {}", stderr);
}

#[test]
fn plain_output_warns_on_stderr_when_confidence_is_zero() {
    let seq = "ACGTCTGAAGCTTAGCGATCGTAGCTAACCGTTAGCGATC";
    let input = TempFile::new("short_len.txt", &format!("===\n{seq}\n{seq}\n"));

    let output = Command::new(bbs_bin())
        .args([input.path_str(), "-l", "15"])
        .output()
        .expect("failed to execute bbs");
    assert!(output.status.success());
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(
        stderr.contains("did not reach both ends"),
        "expected stderr warning, got: {}",
        stderr
    );
}
#[test]
fn huge_target_length_does_not_oom() {
    let seq = "ACGTCTGAAGCTTAGCGATCGTAGCTAACC";
    let input = TempFile::new("huge_len.txt", &format!("===\n{seq}\n{seq}\n"));

    let output = Command::new(bbs_bin())
        .args([input.path_str(), "-l", "1000000000"])
        .output()
        .expect("failed to execute bbs");

    assert!(
        output.status.success(),
        "stderr: {}",
        String::from_utf8_lossy(&output.stderr)
    );
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(
        stderr.contains("did not reach both ends"),
        "expected incomplete-path warning on stderr, got: {}",
        stderr
    );
}