import numpy as np

from app.cpu_engine import (
    find_candidates as find_candidates_cpu,
    find_candidates_both_strands as find_candidates_cpu_both_strands,
    has_valid_pam,
    scan_both_strands_with_fn,
)
from app.dna import normalize_sequence
from app.scoring import build_candidate

try:
    from numba import cuda
    _CUDA_IMPORT_ERROR = None
except Exception as exc:
    cuda = None
    _CUDA_IMPORT_ERROR = exc


def is_cuda_available() -> bool:
    """
    Return True when Numba CUDA is available and a CUDA GPU is detected.
    """
    if cuda is None:
        return False
    try:
        return bool(cuda.is_available())
    except Exception:
        return False


def _scan_kernel_impl(
    sequence,
    guide,
    output,
    guide_length,
    sequence_length,
    max_mismatches,
    require_pam,
):
    # Each GPU thread handles one starting position
    start = cuda.grid(1)

    if start >= output.size:
        return

    mismatches = 0

    # Compare the guide with this genome window
    for i in range(guide_length):
        if sequence[start + i] != guide[i]:
            mismatches += 1
            if mismatches > max_mismatches:
                break

    # Default: this position is not a candidate
    output[start] = -1

    if mismatches <= max_mismatches:
        if not require_pam:
            output[start] = mismatches
            return

        pam_start = start + guide_length
        if pam_start + 2 >= sequence_length:
            return

        pam_first = sequence[pam_start]
        pam_second = sequence[pam_start + 1]
        pam_third = sequence[pam_start + 2]

        # PAM pattern NGG, where N is A/T/G/C
        valid_first = (
            pam_first == 65
            or pam_first == 84
            or pam_first == 71
            or pam_first == 67
        )

        if valid_first and pam_second == 71 and pam_third == 71:
            output[start] = mismatches


scan_kernel = cuda.jit(_scan_kernel_impl) if cuda is not None else None


def find_candidates_cuda(
    sequence: str,
    guide: str,
    max_mismatches: int = 2,
    require_pam: bool = True,
    strand: str = "+",
) -> list[dict]:
    """
    GPU-based CRISPR candidate scanner.
    Returns unified candidate dictionaries matching cpu_engine.py.
    """
    sequence = normalize_sequence(sequence)
    guide = normalize_sequence(guide)

    if not guide:
        raise ValueError("Guide sequence cannot be empty")

    if max_mismatches < 0:
        raise ValueError("Maximum mismatches cannot be negative")

    if cuda is None:
        raise RuntimeError(
            f"CUDA GPU is not available ({_CUDA_IMPORT_ERROR}). "
            "Check NVIDIA GPU, CUDA Toolkit, and drivers."
        )

    if not is_cuda_available():
        raise RuntimeError(
            "CUDA GPU is not available. Check NVIDIA GPU and drivers."
        )

    guide_length = len(guide)
    sequence_length = len(sequence)

    n_windows = (
        sequence_length - guide_length - 2
        if require_pam
        else sequence_length - guide_length + 1
    )

    if n_windows <= 0:
        return []

    sequence_array = np.frombuffer(sequence.encode("ascii"), dtype=np.uint8)
    guide_array = np.frombuffer(guide.encode("ascii"), dtype=np.uint8)

    d_sequence = cuda.to_device(sequence_array)
    d_guide = cuda.to_device(guide_array)
    d_output = cuda.device_array(n_windows, dtype=np.int32)

    threads_per_block = 128
    blocks_per_grid = (n_windows + threads_per_block - 1) // threads_per_block

    scan_kernel[blocks_per_grid, threads_per_block](
        d_sequence,
        d_guide,
        d_output,
        guide_length,
        sequence_length,
        max_mismatches,
        1 if require_pam else 0,
    )

    mismatch_results = d_output.copy_to_host()

    candidates = []
    for start, mismatches in enumerate(mismatch_results):
        if mismatches < 0:
            continue

        end = start + guide_length
        target = sequence[start:end]
        pam = sequence[end:end + 3] if end + 3 <= sequence_length else ""
        pam_valid = has_valid_pam(pam)

        candidates.append(
            build_candidate(
                start=start,
                end=end,
                target=target,
                guide=guide,
                pam=pam,
                pam_valid=pam_valid,
                strand=strand,
            )
        )

    return candidates


def find_candidates_auto(
    sequence: str,
    guide: str,
    max_mismatches: int = 2,
    require_pam: bool = True,
    scan_both_strands: bool = False,
) -> list[dict]:
    """
    Run CRISPR candidate scanning on an NVIDIA CUDA GPU when available,
    falling back to the CPU engine otherwise.
    """
    if is_cuda_available():
        if scan_both_strands:
            return scan_both_strands_with_fn(
                sequence,
                guide,
                find_candidates_cuda,
                max_mismatches=max_mismatches,
                require_pam=require_pam,
            )
        return find_candidates_cuda(
            sequence,
            guide,
            max_mismatches=max_mismatches,
            require_pam=require_pam,
            strand="+",
        )

    if scan_both_strands:
        return find_candidates_cpu_both_strands(
            sequence,
            guide,
            max_mismatches=max_mismatches,
            require_pam=require_pam,
        )

    return find_candidates_cpu(
        sequence,
        guide,
        max_mismatches=max_mismatches,
        require_pam=require_pam,
    )
