import pytest

def test_process_record():
    from app.dash_engine import process_record

    record = {"id": "seq1", "sequence": "ATGCGTAGG"}
    guide = "ATGCGT"
    max_mismatches = 1

    result = process_record(record, guide, max_mismatches)

    assert result["sequence_id"] == "seq1"
    assert result["sequence_length"] == 9
    assert len(result["candidates"]) == 1
    assert result["candidates"][0]["mismatches"] == 0

def test_scan_fasta_distributed():
    from app.dash_engine import scan_fasta_distributed

    records = [
        {"id": "seq1", "sequence": "ATGCGTAGG"},
        {"id": "seq2", "sequence": "ATGCTTAGG"}
    ]
    guide = "ATGCGT"

    results = scan_fasta_distributed(records, guide, max_mismatches=1, n_workers=2)

    assert len(results) == 2
    assert results[0]["sequence_id"] == "seq1"
    assert results[0]["sequence_length"] == 9
    assert len(results[0]["candidates"]) == 1
    assert results[0]["candidates"][0]["mismatches"] == 0

    assert results[1]["sequence_id"] == "seq2"
    assert results[1]["sequence_length"] == 9
    assert len(results[1]["candidates"]) == 1
    assert results[1]["candidates"][0]["mismatches"] == 1