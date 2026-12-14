import csv
import io
import json
import time

from app.cpu_engine import (
    find_candidates,
    find_candidates_both_strands,
    scan_both_strands_with_fn,
)
from app.cuda_engine import find_candidates_cuda, is_cuda_available
from app.dash_engine import scan_fasta_distributed
from app.dna import base_composition, gc_content, normalize_sequence, validate_dna
from app.parser import parse_fasta, parse_fasta_text

SUPPORTED_BACKENDS = ("auto", "cpu", "cuda", "dask")


def resolve_backend(backend: str) -> str:
    """
    Resolve a requested execution backend ('auto', 'cpu', 'cuda', 'dask')
    into the concrete engine that will execute the scan.
    """
    normalized = (backend or "auto").strip().lower()
    if normalized not in SUPPORTED_BACKENDS:
        raise ValueError(
            f"Unsupported backend '{backend}'. Choose from: {', '.join(SUPPORTED_BACKENDS)}"
        )

    if normalized == "auto":
        return "cuda" if is_cuda_available() else "cpu"

    if normalized == "cuda" and not is_cuda_available():
        raise RuntimeError(
            "CUDA backend was requested, but no CUDA-capable GPU is available."
        )

    return normalized


def _scan_single_record(
    sequence: str,
    guide: str,
    max_mismatches: int,
    require_pam: bool,
    resolved_backend: str,
    scan_both_strands: bool,
) -> list[dict]:
    if resolved_backend == "cuda":
        if scan_both_strands:
            return scan_both_strands_with_fn(
                sequence,
                guide,
                find_candidates_cuda,
                max_mismatches=max_mismatches,
                require_pam=require_pam,
            )
        return find_candidates_cuda(
            sequence,
            guide,
            max_mismatches=max_mismatches,
            require_pam=require_pam,
        )

    if scan_both_strands:
        return find_candidates_both_strands(
            sequence,
            guide,
            max_mismatches=max_mismatches,
            require_pam=require_pam,
        )

    return find_candidates(
        sequence,
        guide,
        max_mismatches=max_mismatches,
        require_pam=require_pam,
    )


def scan_records(
    records: list[dict],
    guide: str,
    max_mismatches: int = 2,
    require_pam: bool = False,
    backend: str = "auto",
    n_workers: int = 2,
    scan_both_strands: bool = False,
) -> dict:
    """
    Scan parsed FASTA records with the selected backend and return a unified
    structured report with per-record hits and summary statistics.
    """
    normalized_guide = normalize_sequence(guide)
    if not normalized_guide:
        raise ValueError("Guide sequence cannot be empty.")
    if not validate_dna(normalized_guide, allow_n=False):
        raise ValueError("Guide sequence must contain only A, T, G, and C.")
    if max_mismatches < 0:
        raise ValueError("Maximum mismatches cannot be negative.")
    if not records:
        raise ValueError("No FASTA records provided.")

    resolved_backend = resolve_backend(backend)
    started_at = time.perf_counter()

    if resolved_backend == "dask":
        distributed_results = scan_fasta_distributed(
            records=records,
            guide=normalized_guide,
            max_mismatches=max_mismatches,
            n_workers=n_workers,
            require_pam=require_pam,
            scan_both_strands=scan_both_strands,
        )
        candidates_by_index = [item["candidates"] for item in distributed_results]
    else:
        candidates_by_index = [
            _scan_single_record(
                sequence=record["sequence"],
                guide=normalized_guide,
                max_mismatches=max_mismatches,
                require_pam=require_pam,
                resolved_backend=resolved_backend,
                scan_both_strands=scan_both_strands,
            )
            for record in records
        ]

    duration_ms = round((time.perf_counter() - started_at) * 1000.0, 3)

    analyzed_records = []
    total_bases = 0
    gc_weighted_sum = 0.0
    total_candidates = 0

    for record, candidates in zip(records, candidates_by_index):
        seq = normalize_sequence(record["sequence"])
        seq_len = len(seq)
        gc = round(gc_content(seq), 2)
        is_valid = validate_dna(seq, allow_n=True)

        total_bases += seq_len
        gc_weighted_sum += gc * seq_len
        total_candidates += len(candidates)

        analyzed_records.append(
            {
                "id": record["id"],
                "description": record.get("description", ""),
                "sequence": seq,
                "length": seq_len,
                "is_valid": is_valid,
                "gc": gc,
                "composition": base_composition(seq),
                "candidates": candidates,
            }
        )

    avg_gc = round(gc_weighted_sum / total_bases, 2) if total_bases > 0 else 0.0

    return {
        "guide": normalized_guide,
        "guide_length": len(normalized_guide),
        "guide_gc": round(gc_content(normalized_guide), 2),
        "max_mismatches": max_mismatches,
        "require_pam": bool(require_pam),
        "scan_both_strands": bool(scan_both_strands),
        "requested_backend": (backend or "auto").strip().lower(),
        "backend": resolved_backend,
        "totals": {
            "sequences": len(analyzed_records),
            "bases": total_bases,
            "avg_gc": avg_gc,
            "candidates": total_candidates,
            "duration_ms": duration_ms,
        },
        "records": analyzed_records,
    }


def scan_fasta_file(
    file_path: str,
    guide: str,
    max_mismatches: int = 2,
    require_pam: bool = False,
    backend: str = "auto",
    n_workers: int = 2,
    scan_both_strands: bool = False,
) -> dict:
    """Load a FASTA file from disk and run a unified CRISPR scan."""
    records = parse_fasta(file_path)
    return scan_records(
        records=records,
        guide=guide,
        max_mismatches=max_mismatches,
        require_pam=require_pam,
        backend=backend,
        n_workers=n_workers,
        scan_both_strands=scan_both_strands,
    )


def scan_fasta_text(
    fasta_text: str,
    guide: str,
    max_mismatches: int = 2,
    require_pam: bool = False,
    backend: str = "auto",
    n_workers: int = 2,
    scan_both_strands: bool = False,
) -> dict:
    """Parse raw FASTA text and run a unified CRISPR scan."""
    records = parse_fasta_text(fasta_text)
    return scan_records(
        records=records,
        guide=guide,
        max_mismatches=max_mismatches,
        require_pam=require_pam,
        backend=backend,
        n_workers=n_workers,
        scan_both_strands=scan_both_strands,
    )


def export_report_json(report: dict) -> str:
    """Serialize a scan report as formatted JSON."""
    return json.dumps(report, indent=2)


def export_report_csv(report: dict) -> str:
    """Serialize candidate matches from a scan report as CSV."""
    buffer = io.StringIO()
    writer = csv.writer(buffer)
    writer.writerow(
        [
            "sequence_id",
            "strand",
            "start",
            "end",
            "window",
            "pam",
            "pam_valid",
            "mismatches",
            "mismatch_positions",
            "score",
            "specificity_score",
        ]
    )
    for record in report.get("records", []):
        for cand in record.get("candidates", []):
            writer.writerow(
                [
                    record["id"],
                    cand.get("strand", "+"),
                    cand["start"],
                    cand["end"],
                    cand["sequence"],
                    cand.get("pam") or "",
                    cand.get("pam_valid", False),
                    cand["mismatches"],
                    ";".join(str(p) for p in cand.get("mismatch_positions", [])),
                    cand["score"],
                    cand.get("specificity_score", ""),
                ]
            )
    return buffer.getvalue()


def format_report_text(report: dict) -> str:
    """Render a human-readable CLI summary for a scan report."""
    totals = report["totals"]
    lines = [
        "=" * 64,
        "GeneWeaver - CRISPR Alignment & Off-Target Scanner",
        "=" * 64,
        f"Backend          : {report['backend'].upper()} (requested: {report['requested_backend']})",
        f"Guide            : {report['guide']} ({report['guide_length']} bp, GC {report['guide_gc']}%)",
        f"Max Mismatches   : {report['max_mismatches']}",
        f"Require NGG PAM  : {'Yes' if report['require_pam'] else 'No'}",
        f"Strands          : {'Forward & Reverse (+/-)' if report['scan_both_strands'] else 'Forward (+)'}",
        f"Sequences        : {totals['sequences']} ({totals['bases']} bp, avg GC {totals['avg_gc']}%)",
        f"Total Candidates : {totals['candidates']} in {totals['duration_ms']:.2f} ms",
        "-" * 64,
    ]

    for record in report["records"]:
        desc = f" ({record['description']})" if record.get("description") else ""
        lines.append(
            f"[{record['id']}{desc}] {record['length']} bp | GC {record['gc']}% | {len(record['candidates'])} candidate(s)"
        )
        for cand in record["candidates"]:
            pam_label = cand["pam"] or "---"
            pam_tag = " [NGG]" if cand["pam_valid"] else ""
            lines.append(
                f"  {cand['strand']} [{cand['start']:>4}:{cand['end']:<4}] "
                f"{cand['sequence']}  PAM={pam_label}{pam_tag}  "
                f"mm={cand['mismatches']}  score={cand['score']}  spec={cand['specificity_score']}%"
            )

    lines.append("=" * 64)
    return "\n".join(lines)
