def count_mismatches(sequence_a, sequence_b):
    """
    Count differences between two DNA sequences.
    """
    if len(sequence_a) != len(sequence_b):
        raise ValueError("Sequences must have equal length")

    mismatches = 0

    for base_a, base_b in zip(sequence_a.upper(), sequence_b.upper()):
        if base_a != base_b:
            mismatches += 1

    return mismatches


def find_mismatch_positions(guide: str, target: str) -> list[int]:
    """
    Return 0-based indices where guide and target bases differ.
    """
    if len(guide) != len(target):
        raise ValueError("Sequences must have equal length")

    guide_u = guide.upper()
    target_u = target.upper()
    return [idx for idx, (a, b) in enumerate(zip(guide_u, target_u)) if a != b]


def compute_specificity_score(
    guide: str,
    target: str,
    pam: str | None = None,
    pam_valid: bool | None = None,
) -> float:
    """
    Compute a normalized 0-100 CRISPR alignment specificity score.

    Seed-region mismatches (closer to the 3' PAM end of the guide) receive a
    higher penalty than 5' distal mismatches. Valid NGG PAMs preserve full
    specificity, while missing or non-NGG PAMs apply a multiplicative penalty.
    """
    if len(guide) != len(target):
        raise ValueError("Sequences must have equal length")

    guide_len = len(guide)
    if guide_len == 0:
        return 0.0

    mismatch_positions = find_mismatch_positions(guide, target)
    if not mismatch_positions:
        base_score = 100.0
    else:
        total_weight = 0.0
        penalty_weight = 0.0
        mismatch_set = set(mismatch_positions)

        for idx in range(guide_len):
            # Weight increases linearly from 1.0 (5' end) to 2.5 (3' PAM-proximal seed)
            pos_weight = 1.0 + 1.5 * ((idx + 1) / guide_len)
            total_weight += pos_weight
            if idx in mismatch_set:
                penalty_weight += pos_weight

        base_score = max(0.0, 100.0 * (1.0 - (penalty_weight / total_weight)))

    if pam_valid is None and pam is not None:
        pam_u = pam.upper()
        pam_valid = len(pam_u) == 3 and pam_u[0] in "ATGC" and pam_u[1:] == "GG"

    if pam_valid is False:
        base_score *= 0.65

    return round(base_score, 2)


def build_candidate(
    start: int,
    end: int,
    target: str,
    guide: str,
    pam: str | None = None,
    pam_valid: bool = False,
    strand: str = "+",
) -> dict:
    """
    Build a canonical candidate match dictionary shared across CPU, GPU, and Dask engines.
    """
    mismatch_positions = find_mismatch_positions(guide, target)
    mismatches = len(mismatch_positions)
    return {
        "start": start,
        "end": end,
        "strand": strand,
        "sequence": target,
        "pam": pam if pam else None,
        "pam_valid": bool(pam_valid),
        "mismatches": mismatches,
        "mismatch_positions": mismatch_positions,
        "score": len(guide) - mismatches,
        "specificity_score": compute_specificity_score(
            guide,
            target,
            pam=pam,
            pam_valid=pam_valid,
        ),
    }
