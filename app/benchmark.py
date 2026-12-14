import random
import time

from app.cpu_engine import find_candidates
from app.cuda_engine import find_candidates_cuda, is_cuda_available
from app.dash_engine import scan_fasta_distributed
from app.dna import normalize_sequence, validate_dna


def generate_synthetic_records(
    num_records: int = 4,
    sequence_length: int = 10000,
    guide: str = "ATGCGT",
    seed: int = 42,
) -> list[dict]:
    """
    Generate deterministic synthetic FASTA records with embedded target + NGG PAM sites
    for reproducible throughput benchmarking.
    """
    if num_records <= 0:
        raise ValueError("num_records must be positive.")
    if sequence_length <= len(guide) + 3:
        raise ValueError("sequence_length must exceed guide length + 3.")

    rng = random.Random(seed)
    bases = ("A", "T", "G", "C")
    motif = f"{normalize_sequence(guide)}AGG"
    records = []

    for idx in range(num_records):
        chars = [rng.choice(bases) for _ in range(sequence_length)]
        # Plant a few deterministic exact matches with valid NGG PAM
        for offset in (sequence_length // 5, sequence_length // 2, (4 * sequence_length) // 5):
            if offset + len(motif) <= sequence_length:
                chars[offset:offset + len(motif)] = list(motif)

        records.append(
            {
                "id": f"synthetic_{idx + 1}",
                "description": f"Benchmark sequence ({sequence_length} bp)",
                "sequence": "".join(chars),
            }
        )

    return records


def _measure_engine(name: str, total_bases: int, fn) -> dict:
    start = time.perf_counter()
    candidates_count = fn()
    elapsed_sec = max(time.perf_counter() - start, 1e-9)
    duration_ms = round(elapsed_sec * 1000.0, 3)
    throughput = round(total_bases / elapsed_sec, 1)
    return {
        "backend": name,
        "status": "completed",
        "duration_ms": duration_ms,
        "throughput_bp_per_sec": throughput,
        "candidates_found": candidates_count,
        "reason": None,
    }


def run_benchmarks(
    num_records: int = 4,
    sequence_length: int = 10000,
    guide: str = "ATGCGT",
    max_mismatches: int = 2,
    require_pam: bool = True,
    n_workers: int = 2,
    include_dask: bool = True,
    include_cuda: bool = True,
) -> dict:
    """
    Benchmark GeneWeaver engines (CPU, optional Dask distributed, optional CUDA GPU)
    and return timing and throughput metrics.
    """
    normalized_guide = normalize_sequence(guide)
    if not normalized_guide or not validate_dna(normalized_guide, allow_n=False):
        raise ValueError("Guide sequence must be non-empty and contain only A, T, G, C.")

    records = generate_synthetic_records(
        num_records=num_records,
        sequence_length=sequence_length,
        guide=normalized_guide,
    )
    total_bases = sum(len(r["sequence"]) for r in records)
    results = []

    def _run_cpu() -> int:
        return sum(
            len(
                find_candidates(
                    r["sequence"],
                    normalized_guide,
                    max_mismatches=max_mismatches,
                    require_pam=require_pam,
                )
            )
            for r in records
        )

    cpu_result = _measure_engine("cpu", total_bases, _run_cpu)
    results.append(cpu_result)
    cpu_ms = cpu_result["duration_ms"]

    if include_cuda:
        if is_cuda_available():
            try:
                # Warm up JIT compilation on a small slice before timing
                find_candidates_cuda(
                    records[0]["sequence"][: min(128, len(records[0]["sequence"]))],
                    normalized_guide,
                    max_mismatches=max_mismatches,
                    require_pam=require_pam,
                )
                cuda_result = _measure_engine(
                    "cuda",
                    total_bases,
                    lambda: sum(
                        len(
                            find_candidates_cuda(
                                r["sequence"],
                                normalized_guide,
                                max_mismatches=max_mismatches,
                                require_pam=require_pam,
                            )
                        )
                        for r in records
                    ),
                )
                results.append(cuda_result)
            except Exception as exc:
                results.append(
                    {
                        "backend": "cuda",
                        "status": "failed",
                        "duration_ms": None,
                        "throughput_bp_per_sec": None,
                        "candidates_found": None,
                        "reason": str(exc),
                    }
                )
        else:
            results.append(
                {
                    "backend": "cuda",
                    "status": "skipped",
                    "duration_ms": None,
                    "throughput_bp_per_sec": None,
                    "candidates_found": None,
                    "reason": "CUDA GPU not detected",
                }
            )

    if include_dask:
        try:
            dask_result = _measure_engine(
                "dask",
                total_bases,
                lambda: sum(
                    len(item["candidates"])
                    for item in scan_fasta_distributed(
                        records,
                        normalized_guide,
                        max_mismatches=max_mismatches,
                        n_workers=n_workers,
                        require_pam=require_pam,
                    )
                ),
            )
            results.append(dask_result)
        except Exception as exc:
            results.append(
                {
                    "backend": "dask",
                    "status": "unavailable",
                    "duration_ms": None,
                    "throughput_bp_per_sec": None,
                    "candidates_found": None,
                    "reason": f"Dask cluster unavailable: {exc}",
                }
            )

    for entry in results:
        if entry["duration_ms"] and cpu_ms > 0:
            entry["speedup_vs_cpu"] = round(cpu_ms / entry["duration_ms"], 2)
        else:
            entry["speedup_vs_cpu"] = None

    return {
        "config": {
            "num_records": num_records,
            "sequence_length": sequence_length,
            "total_bases": total_bases,
            "guide": normalized_guide,
            "max_mismatches": max_mismatches,
            "require_pam": require_pam,
            "n_workers": n_workers,
        },
        "results": results,
    }


def format_benchmark_text(report: dict) -> str:
    """Format a benchmark report as a readable CLI table."""
    cfg = report["config"]
    lines = [
        "=" * 72,
        "GeneWeaver - Engine Performance Benchmark",
        "=" * 72,
        (
            f"Workload: {cfg['num_records']} record(s) x {cfg['sequence_length']} bp "
            f"({cfg['total_bases']} total bp) | guide={cfg['guide']} | "
            f"max_mm={cfg['max_mismatches']} | pam={cfg['require_pam']}"
        ),
        "-" * 72,
        f"{'Backend':<10} {'Status':<12} {'Time (ms)':<12} {'Throughput (bp/s)':<20} {'Speedup':<10} {'Hits'}",
        "-" * 72,
    ]

    for row in report["results"]:
        time_str = f"{row['duration_ms']:.2f}" if row["duration_ms"] is not None else "-"
        tp_str = f"{row['throughput_bp_per_sec']:.1f}" if row["throughput_bp_per_sec"] is not None else "-"
        sp_str = f"{row['speedup_vs_cpu']:.2f}x" if row["speedup_vs_cpu"] is not None else "-"
        hits_str = str(row["candidates_found"]) if row["candidates_found"] is not None else "-"
        line = f"{row['backend']:<10} {row['status']:<12} {time_str:<12} {tp_str:<20} {sp_str:<10} {hits_str}"
        if row.get("reason"):
            line += f"  ({row['reason']})"
        lines.append(line)

    lines.append("=" * 72)
    return "\n".join(lines)
