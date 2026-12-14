from app.benchmark import (
    format_benchmark_text,
    generate_synthetic_records,
    run_benchmarks,
)


def test_generate_synthetic_records():
    records = generate_synthetic_records(num_records=3, sequence_length=200, guide="ATGCGT")
    assert len(records) == 3
    assert all(len(r["sequence"]) == 200 for r in records)
    assert all("ATGCGTAGG" in r["sequence"] for r in records)


def test_run_benchmarks_cpu():
    report = run_benchmarks(
        num_records=2,
        sequence_length=300,
        guide="ATGCGT",
        include_dask=False,
    )
    assert report["config"]["total_bases"] == 600
    cpu_row = next(r for r in report["results"] if r["backend"] == "cpu")
    assert cpu_row["status"] == "completed"
    assert cpu_row["candidates_found"] >= 6
    assert cpu_row["speedup_vs_cpu"] == 1.0

    text = format_benchmark_text(report)
    assert "GeneWeaver - Engine Performance Benchmark" in text
    assert "cpu" in text
