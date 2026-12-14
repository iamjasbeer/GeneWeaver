from app.dna import normalize_sequence, reverse_complement
from app.scoring import build_candidate, count_mismatches


def has_valid_pam(pam: str) -> bool:
    """
    Check whether a 3-base PAM matches NGG.
    N represents any concrete DNA base: A, T, G, or C.
    """
    pam = pam.upper()

    if len(pam) != 3:
        return False

    return pam[0] in "ATGC" and pam[1:] == "GG"


def find_candidates(
    sequence: str,
    guide: str,
    max_mismatches: int = 2,
    require_pam: bool = False,
    strand: str = "+",
) -> list[dict]:
    """
    Scan a DNA sequence using a sliding window and return unified CRISPR
    candidate dictionaries within the mismatch threshold.
    """
    sequence = normalize_sequence(sequence)
    guide = normalize_sequence(guide)

    if not guide:
        raise ValueError("Guide sequence cannot be empty")

    if max_mismatches < 0:
        raise ValueError("Maximum mismatches cannot be negative")

    guide_length = len(guide)
    seq_length = len(sequence)
    limit = seq_length - guide_length - 2 if require_pam else seq_length - guide_length + 1
    if limit <= 0:
        return []

    candidates = []

    for start in range(limit):
        end = start + guide_length
        window = sequence[start:end]
        pam = sequence[end:end + 3] if end + 3 <= seq_length else ""
        pam_valid = has_valid_pam(pam)

        if require_pam and not pam_valid:
            continue

        mismatches = count_mismatches(guide, window)
        if mismatches <= max_mismatches:
            candidates.append(
                build_candidate(
                    start=start,
                    end=end,
                    target=window,
                    guide=guide,
                    pam=pam,
                    pam_valid=pam_valid,
                    strand=strand,
                )
            )

    return candidates


def scan_both_strands_with_fn(
    sequence: str,
    guide: str,
    scan_fn,
    max_mismatches: int = 2,
    require_pam: bool = False,
) -> list[dict]:
    """
    Scan both forward (+) and reverse (-) DNA strands using the provided
    single-strand scanning function and map hits to forward-strand coordinates.
    """
    normalized = normalize_sequence(sequence)
    seq_length = len(normalized)

    forward_hits = scan_fn(
        normalized,
        guide,
        max_mismatches=max_mismatches,
        require_pam=require_pam,
        strand="+",
    )

    rc_sequence = reverse_complement(normalized)
    rc_hits = scan_fn(
        rc_sequence,
        guide,
        max_mismatches=max_mismatches,
        require_pam=require_pam,
        strand="-",
    )

    reverse_hits = [
        {
            **hit,
            "start": seq_length - hit["end"],
            "end": seq_length - hit["start"],
        }
        for hit in rc_hits
    ]

    combined = forward_hits + reverse_hits
    combined.sort(key=lambda item: (item["start"], 0 if item["strand"] == "+" else 1))
    return combined


def find_candidates_both_strands(
    sequence: str,
    guide: str,
    max_mismatches: int = 2,
    require_pam: bool = False,
) -> list[dict]:
    """
    Scan both forward (+) and reverse (-) DNA strands and map all matches
    back to 0-based forward-strand coordinates.
    """
    return scan_both_strands_with_fn(
        sequence,
        guide,
        find_candidates,
        max_mismatches=max_mismatches,
        require_pam=require_pam,
    )
