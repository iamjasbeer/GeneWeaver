import pytest

from app.cuda_engine import (
    find_candidates_auto,
    find_candidates_cuda,
    is_cuda_available,
)


@pytest.mark.skipif(
    not is_cuda_available(),
    reason="CUDA GPU is not available"
)
def test_cuda_finds_candidate():
    sequence = "ATGCGTAGG"
    guide = "ATGCGT"

    results = find_candidates_cuda(sequence, guide)

    assert len(results) == 1
    assert results[0]["sequence"] == "ATGCGT"
    assert results[0]["pam"] == "AGG"
    assert results[0]["mismatches"] == 0


@pytest.mark.skipif(
    not is_cuda_available(),
    reason="CUDA GPU is not available"
)
def test_cuda_mismatch_count():
    sequence = "ATGCTTAGG"
    guide = "ATGCGT"

    results = find_candidates_cuda(
        sequence,
        guide,
        max_mismatches=1
    )

    assert len(results) == 1
    assert results[0]["mismatches"] == 1


def test_cuda_empty_guide():
    with pytest.raises(ValueError):
        find_candidates_cuda("ATGCGTAGG", "")


def test_cuda_negative_mismatches():
    with pytest.raises(ValueError):
        find_candidates_cuda("ATGCGTAGG", "ATGCGT", -1)


@pytest.mark.skipif(
    is_cuda_available(),
    reason="Only runs when CUDA GPU is unavailable"
)
def test_cuda_unavailable_raises_runtime_error():
    with pytest.raises(RuntimeError):
        find_candidates_cuda("ATGCGTAGG", "ATGCGT")


def test_find_candidates_auto_works_with_or_without_gpu():
    results = find_candidates_auto("ATGCGTAGG", "ATGCGT", max_mismatches=1)
    assert len(results) == 1
    assert results[0]["sequence"] == "ATGCGT"
    assert results[0]["mismatches"] == 0


