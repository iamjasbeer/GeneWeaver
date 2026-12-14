"""GeneWeaver core bioinformatics package."""

from app.cpu_engine import find_candidates, find_candidates_both_strands, has_valid_pam
from app.cuda_engine import find_candidates_auto, find_candidates_cuda, is_cuda_available
from app.dna import (
    VALID_BASES,
    base_composition,
    gc_content,
    normalize_sequence,
    reverse_complement,
    validate_dna,
)
from app.parser import parse_fasta, parse_fasta_text
from app.scoring import (
    build_candidate,
    compute_specificity_score,
    count_mismatches,
    find_mismatch_positions,
)

__all__ = [
    "VALID_BASES",
    "base_composition",
    "build_candidate",
    "compute_specificity_score",
    "count_mismatches",
    "find_candidates",
    "find_candidates_auto",
    "find_candidates_both_strands",
    "find_candidates_cuda",
    "find_mismatch_positions",
    "gc_content",
    "has_valid_pam",
    "is_cuda_available",
    "normalize_sequence",
    "parse_fasta",
    "parse_fasta_text",
    "reverse_complement",
    "validate_dna",
]
