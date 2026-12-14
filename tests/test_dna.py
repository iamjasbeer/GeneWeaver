import pytest
from app.dna import base_composition, gc_content, reverse_complement, validate_dna


def test_validate_dna():
    assert validate_dna("ATGCN")


def test_validate_dna_invalid():
    assert not validate_dna("ATGX")


def test_gc_content():
    assert gc_content("GGCCAT") == 66.66666666666666


def test_reverse_complement():
    assert reverse_complement("atgc n") == "NGCAT"


def test_base_composition():
    counts = base_composition("AATTGGCCN")
    assert counts == {"A": 2, "T": 2, "G": 2, "C": 2, "N": 1, "other": 0}
