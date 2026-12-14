import json

import main


def test_cli_default_run(capsys):
    exit_code = main.main([])
    assert exit_code == 0
    captured = capsys.readouterr()
    assert "GeneWeaver" in captured.out
    assert "sequence_1" in captured.out


def test_cli_scan_json_and_output_file(tmp_path, capsys):
    out_file = tmp_path / "out.json"
    exit_code = main.main(
        [
            "scan",
            "--fasta",
            "data/sample.fasta",
            "--guide",
            "ATGCGT",
            "--max-mismatches",
            "1",
            "--require-pam",
            "--both-strands",
            "--backend",
            "cpu",
            "--format",
            "json",
            "--output",
            str(out_file),
        ]
    )
    assert exit_code == 0
    captured = capsys.readouterr()
    data = json.loads(captured.out)
    assert data["backend"] == "cpu"
    assert data["require_pam"] is True
    assert data["scan_both_strands"] is True
    assert out_file.is_file()


def test_cli_benchmark_json(capsys):
    exit_code = main.main(
        [
            "benchmark",
            "--records",
            "2",
            "--length",
            "200",
            "--no-dask",
            "--format",
            "json",
        ]
    )
    assert exit_code == 0
    data = json.loads(capsys.readouterr().out)
    assert data["config"]["total_bases"] == 400
