<p align="center">
  <img src="./logo.png" alt="Logo" width="400"/>
</p>

# Efficient Trace Reconstruction for DNA Data Storage Systems using Bidirectional Beam Search

**BBS** (Bidirectional Beam Search) is a fast, alignment-free trace reconstruction tool for DNA data storage systems written in Rust. It models noisy read clusters as a $k$-mer Markov chain and recovers consensus sequences in linear time with calibrated confidence scores.

## Installation

### Download executable

Download the prebuilt executable from the latest release and make it executable:

```bash
wget [https://github.com/GZHoffie/bbs/releases/download/v0.2.0/bbs](https://github.com/GZHoffie/bbs/releases/download/v0.2.0/bbs)
chmod +x bbs
```

### Build from source

Alternatively, build BBS from source. Install [Rust](https://rust-lang.org/tools/install/) (**1.88+**), then clone and build with Cargo (release builds enable fat LTO and single codegen unit optimization):

```bash
git clone [https://github.com/GZHoffie/bbs.git](https://github.com/GZHoffie/bbs.git)
cd bbs

# Install into ~/.cargo/bin (or build locally with `cargo build --release`)
cargo install --path . --root ~/.cargo
```

Verify the installation by running:

```bash
bbs -h
```

## Quick start

BBS currently supports two input formats (matched case-insensitively):

- `microsoft` (default): cluster blocks delimited by a separator line (e.g., `===`), as used in the [Microsoft Clustered Nanopore Reads (CNR) dataset](https://github.com/microsoft/clustered-nanopore-reads-dataset).
- `dna_storage_toolkit`: cluster count header followed by per-cluster read counts and `sequence,qscore` lines.

### Basic usage

```bash
# Download the Microsoft CNR dataset
git clone [https://github.com/microsoft/clustered-nanopore-reads-dataset.git](https://github.com/microsoft/clustered-nanopore-reads-dataset.git)

# Output reconstructed sequences directly to stdout
# Usage: bbs <input_clusters...> -l <target_length> > <output_file>
bbs clustered-nanopore-reads-dataset/Clusters.txt -l 110 > output.txt
```

For detailed CSV output, use `-o`:

```bash
bbs clustered-nanopore-reads-dataset/Clusters.txt -l 110 -o output_verbose.csv
```

Multiple input files can be passed in a single invocation; all clusters are written sequentially to the same output file with continuous `read_id` numbering:

```bash
bbs part1.txt part2.txt -l 110 -o combined_output.csv
```

### Output CSV format

The CSV file contains 5 columns:

```csv
read_id,reconstruction_result,k,path_weight,confidence
1,ACCATAATGCGTGGGGCCGACCTCGGAATGCGGTCTCCATGCGCGTTTCCTCCAACCTAAGGTAGCCTGTAGTTCATTGGACCTCTGATGGCGCTTATAGAAACCGGGAA,11,-14.9066,0.909951
2,TCGAAGCAGTAGGGCCTACCAAATAGGTTGGTCCTCCGTTGTATCTAAGGATTGAGTTTACCTGGCTTACACGGCAGGTACCGCCAATCTCGTCCGGCTCCGCGGCATCC,8,-32.2539,0.950223
3,AGTTAACGTCCCACGGCGAGGCACTCTTGATCCCCACCTTCAAGAGGTGTACCGGATCATGGAGAACAAGCATACGTCGCACGCACACCATTGGACGGCGAGTGCCGAGT,10,-44.4446,0.853414
```

- `read_id`: 1-based cluster index. Empty clusters emit an empty row (`<read_id>,,0,0.0000,0.000000`) so subsequent IDs remain aligned with input clusters.
- `reconstruction_result`: Reconstructed consensus sequence.
- `k`: Transition $(k+1)$-mer length actually used in the graph (one greater than the state length selected between `-k` and `-K`).
- `path_weight`: $\log_2$ transition score of the best path.
- `confidence`: Softmax confidence score in $[0, 1]$. Reported as `0.0` if reconstruction fails or no path reaches both ends of the target length.

## Parameters

| Flag | Default | Description |
| :--- | :--- | :--- |
| `<FILES>...` | *(required)* | One or more clustered read input files. |
| `-l <LENGTH>` | `100` | Target length of the reconstructed sequences (must be $\ge 1$). |
| `-o <PATH>` | `stdout` | Write verbose CSV output to `<PATH>` instead of plain sequences to `stdout`. |
| `--format <FMT>` | `microsoft` | Input format (case-insensitive): `microsoft` or `dna_storage_toolkit`. |
| `-s <SEP>` | `===` | Cluster boundary separator prefix for `microsoft` format. |
| `-k <K_MIN>` | `4` | Minimum state length $k$ in `1..=62` (graph transitions use $(k+1)$-mers). |
| `-K <K_MAX>` | `62` | Maximum state length $k$ in `1..=62` (must be $\ge$ `-k`). |
| `--k-pass-ratio <R>` | `0.9` | Fraction of eligible reads required to have unique $k$-mers during $k$ selection, in `(0.0, 1.0]`. Use `1.0` to require all eligible reads. At `0.9`, clusters with fewer than 10 eligible reads still require all reads to pass. |
| `-b <WIDTH>` | `20` | Beam width used in beam search (must be $\ge 1$). |
| `-a <ALPHA>` | `1.0` | Laplace smoothing pseudo-count ($\ge 0.0$). |
| `-S` | `false` | Use single-sided beam search instead of bidirectional search. |
| `--confidence-temp <T>` | `ln(2)` ($\approx 0.693147$) | Softmax temperature (natural-log scale) for confidence scoring. At the default `ln(2)`, softmax applies `exp()` directly over $\log_2$ path weights. |
| `-t <THREADS>` | logical CPUs | Number of worker threads for parallel cluster processing (must be $\ge 1$). |
| `-d` | `false` | Enable debug logging of beam search steps. |

Run `bbs -h` for the full CLI reference.

## Behavior & Robustness Notes

- **Deterministic results:** Score ties during beam search and consensus selection are broken deterministically, producing byte-identical output across repeated runs and different thread counts (`-t`).
- **Non-canonical bases:** Unknown characters (such as `N`) are skipped per $k$-mer window rather than being mapped to `A`.
- **Noisy / short reads:** Reads shorter than the current $k$ are skipped during $k$ selection, and `--k-pass-ratio` (default `0.9`) prevents a single repetitive junk read from inflating $k$ across the cluster.
- **Incomplete reconstructions:** Paths that do not reach both ends of the target length are reported with `confidence = 0.0` in CSV mode and emit a warning on `stderr` in plain `stdout` mode.
- **I/O & parser safety:** Invalid CLI arguments, missing files, truncated files, or malformed headers (including huge read counts) exit cleanly with file and line diagnostics instead of panicking. Closed `stdout` pipes (e.g., piping to `head`) terminate cleanly without hanging.

## Development & Testing

Run the unit and end-to-end CLI integration test suite:

```bash
cargo test
```

Run Clippy lint checks (enforced in CI):

```bash
cargo clippy --all-targets -- -D warnings
```

Build an optimized release binary:

```bash
cargo build --release
```

## Citation

Gu Z, Xin H, Sharma P, Goh GY, Wong L, Nagarajan N. [Efficient trace reconstruction in DNA storage systems using bidirectional beam search](https://www.cell.com/iscience/fulltext/S2589-0042(25)02052-8). *iScience*. 2025 Oct 21;28(11):113791. doi: 10.1016/j.isci.2025.113791. PMID: 41280695; PMCID: PMC12630026.