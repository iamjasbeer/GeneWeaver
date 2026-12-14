# GeneWeaver - DNA Sequence Utilities

# Valid DNA bases
VALID_BASES = set("ATGCN")
COMPLEMENT_TABLE = str.maketrans("ATGCNatgcn", "TACGNtacgn")


def normalize_sequence(sequence: str) -> str:
    """
    Remove whitespace and convert DNA sequence to uppercase.
    """
    return "".join(sequence.split()).upper()


def validate_dna(sequence: str, allow_n: bool = True) -> bool:
    """
    Check whether a DNA sequence contains valid bases.
    A, T, G, C are valid.
    N represents an unknown DNA base (optional).
    """
    sequence = normalize_sequence(sequence)

    valid = VALID_BASES if allow_n else set("ATGC")

    return bool(sequence) and all(
        base in valid for base in sequence
    )


def gc_content(sequence: str) -> float:
    """
    Calculate the percentage of G and C bases.
    """
    sequence = normalize_sequence(sequence)

    if not sequence:
        return 0.0

    gc_count = sequence.count("G") + sequence.count("C")

    return (gc_count / len(sequence)) * 100


def reverse_complement(sequence: str) -> str:
    """
    Return the reverse complement of a normalized DNA sequence.
    """
    normalized = normalize_sequence(sequence)
    return normalized.translate(COMPLEMENT_TABLE)[::-1]


def base_composition(sequence: str) -> dict[str, int]:
    """
    Return counts of A, T, G, C, N, and any other characters.
    """
    normalized = normalize_sequence(sequence)
    counts = {base: 0 for base in ("A", "T", "G", "C", "N", "other")}
    for base in normalized:
        if base in counts:
            counts[base] += 1
        else:
            counts["other"] += 1
    return counts
