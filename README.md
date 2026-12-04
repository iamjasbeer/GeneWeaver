# GeneWeaver : GPU-Accelerated CRISPR Alignment Engine
**GeneWeaver** is a Python-based bioinformatics project designed to identify DNA sequence matches and potential CRISPR off-target candidates. It uses a modular architecture with a CPU-based alignment engine, optional NVIDIA CUDA GPU acceleration, and distributed FASTA record processing with Dask.

The project focuses on sequence parsing, DNA validation, mismatch calculation, PAM checking, and scalable genomic sequence scanning.

## 🚀 Features

- **FASTA Parsing:** Read and normalize genomic DNA sequences using Biopython (`app/parser.py`).
- **DNA Validation & Utilities:** Normalize sequences, validate bases (`A`, `T`, `G`, `C`, and optionally `N`), and calculate GC content (`app/dna.py`).
- **Mismatch Scoring:** Count base differences between equal-length guide and target DNA sequences (`app/scoring.py`).
- **CPU Alignment Engine:** Scan reference sequences using a sliding-window algorithm and validate `NGG` PAM motifs (`app/cpu_engine.py`).
- **GPU Acceleration (Numba CUDA):** Parallelize sliding-window matching and `NGG` PAM filtering on NVIDIA GPUs, with automatic CPU fallback via `find_candidates_auto` (`app/cuda_engine.py`).
- **Distributed Processing (Dask):** Distribute FASTA record scanning across local Dask worker processes (`app/dash_engine.py`).
- **Automated Testing:** Unit tests for all modules using Pytest (`tests/`).

## 🛠️ Tech Stack

| Technology | Purpose |
|---|---|
| Python | Core programming language |
| Biopython | FASTA sequence parsing |
| NumPy | Numerical computing & byte-array encoding |
| Numba CUDA | Optional NVIDIA GPU acceleration |
| Dask (`dask[distributed]`) | Optional distributed FASTA scanning |
| Pytest | Unit testing |

## 📁 Project Structure

```text
GeneWeaver/
│
├── app/
│   ├── cpu_engine.py
│   ├── cuda_engine.py
│   ├── dash_engine.py
│   ├── dna.py
│   ├── parser.py
│   └── scoring.py
│
├── data/
│   └── sample.fasta
│
├── tests/
│   ├── test_cpu_engine.py
│   ├── test_cuda_engine.py
│   ├── test_dash_engine.py
│   ├── test_dna.py
│   ├── test_parser.py
│   └── test_scoring.py
│
├── main.py
├── pytest.ini
├── requirements.txt
├── README.md
└── .gitignore
```

## ⚙️ Installation

### 1. Clone the repository

```bash
git clone https://github.com/iamjasbeer/GeneWeaver.git
cd GeneWeaver
```

### 2. Create a virtual environment

Windows PowerShell:

```powershell
python -m venv geneweaver_env
.\geneweaver_env\Scripts\Activate.ps1
```

### 3. Install dependencies

```bash
python -m pip install --upgrade pip
pip install -r requirements.txt
```

> **Note:** `numba-cuda[cu13]` requires an NVIDIA GPU, NVIDIA driver, and CUDA runtime to execute GPU kernels. When no CUDA GPU is available, `find_candidates_auto` automatically falls back to the CPU engine.

## 🧪 Usage

### Run the CLI scanner

Scan `data/sample.fasta` using automatic GPU/CPU backend selection:

```bash
python main.py
```

### Parse a FASTA file

```python
from app.parser import parse_fasta

records = parse_fasta("data/sample.fasta")

for record in records:
    print(record["id"])
    print(record["sequence"])
```

### Calculate DNA mismatches

```python
from app.scoring import count_mismatches

guide = "ATGCGT"
target = "ATGCTT"

mismatches = count_mismatches(guide, target)

print("Mismatches:", mismatches)
```

### Find matching DNA candidates (CPU / Auto GPU)

```python
from app.cpu_engine import find_candidates
from app.cuda_engine import find_candidates_auto

reference = "ATGCGTAGGTTAGC"
guide = "ATGCGT"

# CPU sliding-window scan
cpu_candidates = find_candidates(reference, guide, max_mismatches=2)

# Automatic CUDA GPU scan (checks NGG PAM) with CPU fallback
auto_candidates = find_candidates_auto(reference, guide, max_mismatches=2)

for candidate in auto_candidates:
    print(candidate)
```

### Distributed FASTA scanning with Dask

```python
from app.parser import parse_fasta
from app.dash_engine import scan_fasta_distributed

records = parse_fasta("data/sample.fasta")
results = scan_fasta_distributed(records, guide="ATGCGT", max_mismatches=2, n_workers=2)

for item in results:
    print(item["sequence_id"], len(item["candidates"]))
```

## 🧬 How It Works

GeneWeaver uses a sliding-window approach to scan reference DNA sequences:

1. Load and normalize DNA sequences from a FASTA file.
2. Slide a window of the guide length across each reference sequence.
3. Count mismatches for each window (on CPU, across Dask workers per FASTA record, or in parallel across GPU threads via Numba CUDA).
4. In the CUDA engine, validate the adjacent 3-base `NGG` PAM motif and compute a candidate score.
5. Return candidate regions within the specified mismatch threshold.

## 🧪 Run Tests

Execute the full test suite (configured via `pytest.ini`):

```bash
python -m pytest -v
```

Run a specific test file:

```bash
python -m pytest tests/test_dna.py -v
```

> **Note:** Hardware-dependent CUDA tests in `tests/test_cuda_engine.py` are automatically skipped if no CUDA-capable GPU is detected.

## 🗺️ Development Roadmap

- [x] DNA sequence utilities
- [x] FASTA parsing
- [x] Mismatch calculation
- [x] CPU-based sequence matching
- [x] GPU acceleration using Numba CUDA (with automatic CPU fallback)
- [x] Distributed sequence processing using Dask
- [ ] Unified CRISPR PAM filtering and off-target scoring across CPU & GPU engines
- [ ] Text-based / interactive CLI options
- [ ] Performance benchmarking

## 🎯 Project Objective

The long-term objective of GeneWeaver is to build a modular and performance-focused CRISPR alignment engine capable of processing large genomic sequences using CPU, GPU, and distributed computing techniques.

## ⚠️ Disclaimer

GeneWeaver is an educational bioinformatics project and is not intended for clinical, diagnostic, or therapeutic use. Candidate matches and scores should not be interpreted as experimentally validated biological predictions.

## 👨‍💻 Author

**Jasbeer Singh**

GitHub: [iamjasbeer](https://github.com/iamjasbeer)

