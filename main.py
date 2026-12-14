import argparse
import json
import sys
from pathlib import Path

from app.benchmark import format_benchmark_text, run_benchmarks
from app.scanner import (
    SUPPORTED_BACKENDS,
    export_report_csv,
    export_report_json,
    format_report_text,
    scan_fasta_file,
)
from app.server import serve

FASTA_FILE = "data/sample.fasta"
GUIDE_SEQUENCE = "ATGCGT"
MAX_MISMATCHES = 2


def _add_scan_arguments(parser: argparse.ArgumentParser) -> None:
    parser.add_argument(
        "--fasta",
        default=FASTA_FILE,
        help=f"Path to FASTA file (default: {FASTA_FILE})",
    )
    parser.add_argument(
        "--guide",
        default=GUIDE_SEQUENCE,
        help=f"Guide DNA sequence (default: {GUIDE_SEQUENCE})",
    )
    parser.add_argument(
        "--max-mismatches",
        type=int,
        default=MAX_MISMATCHES,
        help=f"Maximum allowed mismatches (default: {MAX_MISMATCHES})",
    )
    parser.add_argument(
        "--require-pam",
        action="store_true",
        help="Require a valid 3' NGG PAM motif",
    )
    parser.add_argument(
        "--both-strands",
        action="store_true",
        help="Scan both forward (+) and reverse (-) DNA strands",
    )
    parser.add_argument(
        "--backend",
        choices=SUPPORTED_BACKENDS,
        default="auto",
        help="Execution backend (default: auto)",
    )
    parser.add_argument(
        "--workers",
        type=int,
        default=2,
        help="Number of Dask worker processes when --backend dask (default: 2)",
    )
    parser.add_argument(
        "--format",
        choices=("text", "json", "csv"),
        default="text",
        help="Output format (default: text)",
    )
    parser.add_argument(
        "--output",
        default=None,
        help="Optional output file path to write results",
    )


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="geneweaver",
        description="GeneWeaver - GPU/CPU/Dask CRISPR Alignment & Off-Target Scanner",
    )
    subparsers = parser.add_subparsers(dest="command")

    scan_parser = subparsers.add_parser("scan", help="Scan a FASTA file for CRISPR candidates")
    _add_scan_arguments(scan_parser)

    serve_parser = subparsers.add_parser("serve", help="Start the GeneWeaver full-stack web dashboard")
    serve_parser.add_argument("--host", default="127.0.0.1", help="Bind host (default: 127.0.0.1)")
    serve_parser.add_argument("--port", type=int, default=8000, help="Bind port (default: 8000)")
    serve_parser.add_argument("--open", action="store_true", help="Open the dashboard in a web browser")

    bench_parser = subparsers.add_parser("benchmark", help="Benchmark CPU, CUDA, and Dask engines")
    bench_parser.add_argument("--records", type=int, default=4, help="Synthetic FASTA record count (default: 4)")
    bench_parser.add_argument("--length", type=int, default=10000, help="Length per record in bp (default: 10000)")
    bench_parser.add_argument("--guide", default=GUIDE_SEQUENCE, help=f"Guide sequence (default: {GUIDE_SEQUENCE})")
    bench_parser.add_argument("--max-mismatches", type=int, default=MAX_MISMATCHES, help="Max mismatches (default: 2)")
    bench_parser.add_argument("--no-pam", action="store_true", help="Disable NGG PAM filtering during benchmark")
    bench_parser.add_argument("--no-dask", action="store_true", help="Skip Dask distributed benchmark")
    bench_parser.add_argument("--workers", type=int, default=2, help="Dask worker count (default: 2)")
    bench_parser.add_argument("--format", choices=("text", "json"), default="text", help="Output format")

    subparsers.add_parser("interactive", help="Launch interactive text-based scan wizard")

    return parser


def _render_and_write_scan(report: dict, output_format: str, output_path: str | None) -> str:
    if output_format == "json":
        rendered = export_report_json(report)
    elif output_format == "csv":
        rendered = export_report_csv(report)
    else:
        rendered = format_report_text(report)

    if output_path:
        Path(output_path).write_text(rendered, encoding="utf-8")
    return rendered


def run_interactive() -> int:
    print("=" * 56)
    print("GeneWeaver - Interactive CRISPR Scan Wizard")
    print("=" * 56)
    fasta_path = input(f"FASTA file path [{FASTA_FILE}]: ").strip() or FASTA_FILE
    guide = input(f"Guide sequence [{GUIDE_SEQUENCE}]: ").strip() or GUIDE_SEQUENCE
    mm_raw = input(f"Max mismatches [{MAX_MISMATCHES}]: ").strip()
    max_mm = int(mm_raw) if mm_raw else MAX_MISMATCHES
    pam_raw = input("Require 3' NGG PAM? [y/N]: ").strip().lower()
    require_pam = pam_raw in ("y", "yes")
    strand_raw = input("Scan both strands (+/-)? [y/N]: ").strip().lower()
    both_strands = strand_raw in ("y", "yes")
    backend = input("Backend (auto/cpu/cuda/dask) [auto]: ").strip().lower() or "auto"

    report = scan_fasta_file(
        file_path=fasta_path,
        guide=guide,
        max_mismatches=max_mm,
        require_pam=require_pam,
        backend=backend,
        scan_both_strands=both_strands,
    )
    print()
    print(format_report_text(report))
    return 0


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)

    if args.command is None:
        report = scan_fasta_file(
            file_path=FASTA_FILE,
            guide=GUIDE_SEQUENCE,
            max_mismatches=MAX_MISMATCHES,
            require_pam=False,
            backend="auto",
        )
        print(format_report_text(report))
        return 0

    if args.command == "scan":
        report = scan_fasta_file(
            file_path=args.fasta,
            guide=args.guide,
            max_mismatches=args.max_mismatches,
            require_pam=args.require_pam,
            backend=args.backend,
            n_workers=args.workers,
            scan_both_strands=args.both_strands,
        )
        rendered = _render_and_write_scan(report, args.format, args.output)
        print(rendered)
        return 0

    if args.command == "serve":
        serve(host=args.host, port=args.port, open_browser=args.open)
        return 0

    if args.command == "benchmark":
        bench = run_benchmarks(
            num_records=args.records,
            sequence_length=args.length,
            guide=args.guide,
            max_mismatches=args.max_mismatches,
            require_pam=not args.no_pam,
            n_workers=args.workers,
            include_dask=not args.no_dask,
        )
        if args.format == "json":
            print(json.dumps(bench, indent=2))
        else:
            print(format_benchmark_text(bench))
        return 0

    if args.command == "interactive":
        return run_interactive()

    parser.print_help()
    return 1


if __name__ == "__main__":
    sys.exit(main())
