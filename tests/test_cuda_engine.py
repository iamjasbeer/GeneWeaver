
import pytest
from numba import cuda

from app.cuda_engine import find_candidates_cuda


@pytest.mark.skipif(
    not cuda.is_available(),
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
    not cuda.is_available(),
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
