# GeneWeaver: GPU-Accelerated CRISPR Alignment & Off-Target Scanner

**GeneWeaver** is a full-stack Python & web bioinformatics platform for identifying DNA sequence matches and CRISPR off-target candidates. It combines unified CPU, NVIDIA CUDA GPU, and distributed Dask scanning engines with a CLI, a benchmarking suite, and a connected browser dashboard (`src/`).

## Features

- **FASTA Parsing (`app/parser.py`):** Parse FASTA files (`parse_fasta`) or raw FASTA / headerless DNA text (`parse_fasta_text`) using Biopython.
- **DNA Utilities (`app/dna.py`):** Normalize sequences, validate bases (`A`, `T`, `G`, `C`, and optional `N`), compute GC content, base composition (`base_composition`), and reverse complements (`reverse_complement`).
- **Unified Off-Target Scoring (`app/scoring.py`):** Calculate mismatch counts, exact 0-based mismatch positions (`find_mismatch_positions`), and position-weighted CRISPR specificity scores (`0–100%`) factoring in 3' PAM-proximal seed penalties and `NGG` PAM validity.
- **Unified Alignment Engines (`app/cpu_engine.py`, `app/cuda_engine.py`, `app/dash_engine.py`):** Consistent candidate schema across CPU sliding-window, Numba CUDA GPU, and Dask distributed scanning, with optional `NGG` PAM filtering and dual-strand (`+/-`) scanning.
- **Pipeline & Export (`app/scanner.py`):** High-level scanning orchestration (`scan_fasta_file`, `scan_fasta_text`, `scan_records`) with formatted text, JSON, and CSV exports.
- **Web Server & Connected UI (`app/server.py`, `src/`):** Built-in Python `ThreadingHTTPServer` + JSON API (`/api/health`, `/api/sample`, `/api/scan`, `/api/benchmark`) paired with an interactive dark-mode web dashboard (with standalone browser JS fallback when opened directly via `file://`).
- **Performance Benchmarking (`app/benchmark.py`):** Compare CPU, CUDA GPU, and Dask throughput (`bp/sec` and speedup vs. CPU) on synthetic genomic workloads.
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

1. Clone the repository:

```bash
git clone https://github.com/iamjasbeer/GeneWeaver.git
cd GeneWeaver
```

2. Create and activate a virtual environment (Windows PowerShell):

```powershell
python -m venv geneweaver_env
.\geneweaver_env\Scripts\Activate.ps1
```

3. Install dependencies:

```bash
python -m pip install --upgrade pip
pip install -r requirements.txt
```

> **Note:** `numba-cuda[cu13]` requires an NVIDIA GPU, NVIDIA driver, and CUDA runtime to execute GPU kernels. When no CUDA GPU is available, `auto` mode automatically uses the CPU engine.

## Usage

### 1. Launch the Web Dashboard

Start the Python API server and open `http://127.0.0.1:8000`:

```bash
python main.py serve --open
```

Available server options: `--host` (default `127.0.0.1`), `--port` (default `8000`), `--open`.

### 2. CLI Commands (`main.py`)

| Command | Description | Key Options |
|---|---|---|
| `python main.py` | Default scan of `data/sample.fasta` (`ATGCGT`, `max_mismatches=2`) | — |
| `python main.py scan` | Scan a FASTA file and print or write results | `--fasta`, `--guide`, `--max-mismatches`, `--require-pam`, `--both-strands`, `--backend {auto,cpu,cuda,dask}`, `--workers`, `--format {text,json,csv}`, `--output` |
| `python main.py serve` | Start the web dashboard & JSON API server | `--host`, `--port`, `--open` |
| `python main.py benchmark` | Benchmark CPU, CUDA, and Dask engines | `--records`, `--length`, `--guide`, `--max-mismatches`, `--no-pam`, `--no-dask`, `--workers`, `--format {text,json}` |
| `python main.py interactive` | Launch interactive text-based scan wizard | Interactive prompts |

Example custom scan:

```bash
python main.py scan --fasta data/sample.fasta --guide ATGCGT --max-mismatches 2 --require-pam --both-strands --backend auto --format json --output results.json
```

Example benchmark:

```bash
python main.py benchmark --records 4 --length 10000
```

### 3. HTTP API Endpoints (`app/server.py`)

| Method & Path | Description | Request Body (JSON) |
|---|---|---|
| `GET /` | Serves the web dashboard (`src/index.html`, `styles.css`, `app.js`) | — |
| `GET /api/health` | Reports server status and CUDA/Dask availability | — |
| `GET /api/sample` | Returns contents of `data/sample.fasta` | — |
| `POST /api/scan` | Runs a scan using `app/scanner.py` | `fasta`, `guide`, `max_mismatches`, `require_pam`, `backend`, `n_workers`, `scan_both_strands` |
| `POST /api/benchmark` | Runs engine benchmarks using `app/benchmark.py` | `num_records`, `sequence_length`, `guide`, `max_mismatches`, `require_pam`, `n_workers`, `include_dask` |

### 4. Python Library Usage

```python
from app.scanner import scan_fasta_file, export_report_csv
from app.benchmark import run_benchmarks

report = scan_fasta_file(
    file_path="data/sample.fasta",
    guide="ATGCGT",
    max_mismatches=2,
    require_pam=True,
    backend="auto",
    scan_both_strands=True,
)

print("Total candidates:", report["totals"]["candidates"])
csv_output = export_report_csv(report)

bench = run_benchmarks(num_records=4, sequence_length=10000, include_dask=False)
print(bench["results"])
```

### Unified Candidate Schema

Every engine (`cpu`, `cuda`, `dask`) returns candidates with identical keys:

```json
{
  "start": 0,
  "end": 6,
  "strand": "+",
  "sequence": "ATGCGT",
  "pam": "AGG",
  "pam_valid": true,
  "mismatches": 0,
  "mismatch_positions": [],
  "score": 6,
  "specificity_score": 100.0
}
```

## Run Tests

```bash
python -m pytest -v
```

> **Note:** Hardware-dependent CUDA tests in `tests/test_cuda_engine.py` are skipped automatically when no CUDA GPU is detected. Dask `LocalCluster` tests require permission to create local loopback sockets and worker processes.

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
