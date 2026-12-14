# GeneWeaver: GPU-Accelerated CRISPR Alignment & Off-Target Scanner

**GeneWeaver** is a full-stack Python & web bioinformatics platform for identifying DNA sequence matches and CRISPR off-target candidates. It combines unified CPU, NVIDIA CUDA GPU, and distributed Dask scanning engines with a CLI, a benchmarking suite, and a connected browser dashboard (`src/`).

## Features

- **FASTA Parsing (`app/parser.py`):** Parse FASTA files (`parse_fasta`) or raw FASTA text (`parse_fasta_text`) using Biopython.
- **DNA Utilities (`app/dna.py`):** Normalize sequences, validate bases (`A`, `T`, `G`, `C`, and optional `N`), compute GC content, base composition, and reverse complements.
- **Unified Off-Target Scoring (`app/scoring.py`):** Calculate mismatch counts, exact mismatch positions, and position-weighted CRISPR specificity scores (0-100%) factoring in 3' PAM-proximal seed penalties and `NGG` PAM validity.
- **Unified Alignment Engines (`app/cpu_engine.py`, `app/cuda_engine.py`, `app/dash_engine.py`):** Consistent candidate schema across CPU sliding-window, Numba CUDA GPU, and Dask distributed scanning, with optional `NGG` PAM filtering and dual-strand (`+/-`) scanning.
- **Pipeline & Export (`app/scanner.py`):** High-level scanning orchestration (`scan_fasta_file`, `scan_fasta_text`, `scan_records`) with formatted text, JSON, and CSV exports.
- **Web Server & Connected UI (`app/server.py`, `src/`):** Built-in Python HTTP + JSON API server (`/api/health`, `/api/sample`, `/api/scan`, `/api/benchmark`) paired with an interactive dark-mode web dashboard (with standalone browser fallback when opened directly).
- **Performance Benchmarking (`app/benchmark.py`):** Compare CPU, CUDA GPU, and Dask throughput (`bp/sec` and speedup) on synthetic genomic workloads.
- **CLI & Interactive Wizard (`main.py`):** Run scans, launch the web server, execute benchmarks, or use the interactive text wizard.

## Tech Stack

| Technology | Purpose |
|---|---|
| Python | Core engine, CLI, and HTTP/JSON API server |
| Biopython | FASTA sequence parsing |
| NumPy | Numerical computing & byte-array encoding |
| Numba CUDA | Optional NVIDIA GPU acceleration |
| Dask (`dask[distributed]`) | Optional distributed FASTA scanning |
| HTML / CSS / Vanilla JS | Interactive web dashboard (`src/`) |
| Pytest | Automated unit and integration testing |

## Project Structure

```text
GeneWeaver/
├── app/
│   ├── __init__.py
│   ├── benchmark.py
│   ├── cpu_engine.py
│   ├── cuda_engine.py
│   ├── dash_engine.py
│   ├── dna.py
│   ├── parser.py
│   ├── scanner.py
│   ├── scoring.py
│   └── server.py
├── data/
│   └── sample.fasta
├── src/
│   ├── app.js
│   ├── index.html
│   └── styles.css
├── tests/
│   ├── test_benchmark.py
│   ├── test_cli.py
│   ├── test_cpu_engine.py
│   ├── test_cuda_engine.py
│   ├── test_dash_engine.py
│   ├── test_dna.py
│   ├── test_parser.py
│   ├── test_scanner.py
│   ├── test_scoring.py
│   └── test_server.py
├── main.py
├── pytest.ini
├── requirements.txt
└── README.md
```

## Installation

1. Create and activate a virtual environment (Windows PowerShell):

```powershell
python -m venv geneweaver_env
.\geneweaver_env\Scripts\Activate.ps1
```

2. Install dependencies:

```bash
python -m pip install --upgrade pip
pip install -r requirements.txt
```

> **Note:** `numba-cuda[cu13]` requires an NVIDIA GPU, NVIDIA driver, and CUDA runtime to execute GPU kernels. When no CUDA GPU is available, `auto` mode automatically uses the CPU engine.

## Usage

### Launch the Web Dashboard

Start the Python API server and open `http://127.0.0.1:8000`:

```bash
python main.py serve --open
```

### Run CLI Scans

Default scan on `data/sample.fasta`:

```bash
python main.py
```

Custom scan with PAM filtering, dual-strand scanning, and JSON/CSV export:

```bash
python main.py scan --fasta data/sample.fasta --guide ATGCGT --max-mismatches 2 --require-pam --both-strands --backend auto --format json --output results.json
```

Interactive text-based wizard:

```bash
python main.py interactive
```

### Run Performance Benchmarks

```bash
python main.py benchmark --records 4 --length 10000
```

## Run Tests

```bash
python -m pytest -v
```

> **Note:** Hardware-dependent CUDA tests in `tests/test_cuda_engine.py` are skipped automatically when no CUDA GPU is detected. Dask `LocalCluster` tests require permission to create local loopback sockets/worker processes.

## Development Roadmap

- [x] DNA sequence utilities
- [x] FASTA parsing
- [x] Mismatch calculation
- [x] CPU-based sequence matching
- [x] GPU acceleration using Numba CUDA (with automatic CPU fallback)
- [x] Distributed sequence processing using Dask
- [x] Unified CRISPR PAM filtering and off-target scoring across CPU & GPU engines
- [x] Text-based / interactive CLI options and full-stack web dashboard
- [x] Performance benchmarking

## Disclaimer

GeneWeaver is an educational bioinformatics project and is not intended for clinical, diagnostic, or therapeutic use. Candidate matches and scores should not be interpreted as experimentally validated biological predictions.

## Author

**Jasbeer Singh** — GitHub: [iamjasbeer](https://github.com/iamjasbeer)
