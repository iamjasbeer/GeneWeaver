import pytest

from app.scoring import (
    build_candidate,
    compute_specificity_score,
    count_mismatches,
    find_mismatch_positions,
)


def test_count_mismatches():
    assert count_mismatches("ACGT", "ACGT") == 0
    assert count_mismatches("ACGT", "AGCT") == 2
    assert count_mismatches("AAAA", "TTTT") == 4

    with pytest.raises(ValueError):
        count_mismatches("ACGT", "ACGTA")


def test_find_mismatch_positions():
    assert find_mismatch_positions("ATGCGT", "ATGGGA") == [3, 5]


def test_specificity_score_weights_seed_and_pam():
    exact_valid = compute_specificity_score("ATGCGT", "ATGCGT", pam="AGG", pam_valid=True)
    exact_invalid_pam = compute_specificity_score("ATGCGT", "ATGCGT", pam="ATA", pam_valid=False)
    distal_mm = compute_specificity_score("ATGCGT", "TTGCGT", pam="AGG", pam_valid=True)
    seed_mm = compute_specificity_score("ATGCGT", "ATGCGA", pam="AGG", pam_valid=True)

    assert exact_valid == 100.0
    assert exact_invalid_pam < exact_valid
    assert distal_mm > seed_mm


def test_build_candidate():
    cand = build_candidate(0, 6, "ATGCTT", "ATGCGT", pam="AGG", pam_valid=True, strand="+")
    assert cand["mismatches"] == 1
    assert cand["mismatch_positions"] == [4]
    assert cand["score"] == 5
    assert cand["pam_valid"] is True
    assert cand["strand"] == "+"
    assert 0 < cand["specificity_score"] < 100
