import json
import pytest

from app.scanner import (
    export_report_csv,
    export_report_json,
    format_report_text,
    scan_fasta_file,
    scan_fasta_text,
)


def test_scan_fasta_text_and_exports():
    fasta = ">seq1 sample\nATGCGTAGG\n>seq2 no_pam\nATGCGTATA\n"
    report = scan_fasta_text(
        fasta,
        guide="ATGCGT",
        max_mismatches=0,
        require_pam=True,
        backend="cpu",
    )

    assert report["backend"] == "cpu"
    assert report["totals"]["sequences"] == 2
    assert report["totals"]["candidates"] == 1
    assert report["records"][0]["candidates"][0]["pam"] == "AGG"

    parsed_json = json.loads(export_report_json(report))
    assert parsed_json["totals"]["candidates"] == 1

    csv_text = export_report_csv(report)
    assert "sequence_id,strand,start,end" in csv_text
    assert "seq1,+,0,6,ATGCGT,AGG,True,0" in csv_text

    text = format_report_text(report)
    assert "GeneWeaver" in text
    assert "seq1" in text


def test_scan_sample_fasta_file():
    report = scan_fasta_file("data/sample.fasta", guide="ATGCGT", max_mismatches=2, backend="auto")
    assert report["totals"]["sequences"] == 3
    assert report["totals"]["candidates"] >= 1


def test_scan_invalid_inputs():
    with pytest.raises(ValueError):
        scan_fasta_text(">seq1\nATGCGT", guide="ATGX")

    with pytest.raises(ValueError):
        scan_fasta_text(">seq1\nATGCGT", guide="ATGC", backend="invalid_backend")

    with pytest.raises(ValueError):
        scan_fasta_text("", guide="ATGC")
