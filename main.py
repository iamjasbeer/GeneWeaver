from app.cuda_engine import find_candidates_auto, is_cuda_available
from app.parser import parse_fasta


FASTA_FILE = "data/sample.fasta"

# Example guide sequence
GUIDE_SEQUENCE = "ATGCGT"

MAX_MISMATCHES = 2


def main():
    print("=" * 50)
    print("GeneWeaver - CRISPR Candidate Scanner")
    print("=" * 50)

    backend = "NVIDIA CUDA GPU" if is_cuda_available() else "CPU (GPU unavailable)"
    print(f"Execution backend: {backend}")

    # Step 1: Read sequences from FASTA
    records = parse_fasta(FASTA_FILE)

    print(f"\nLoaded {len(records)} DNA sequence(s)\n")

    total_candidates = 0

    for record in records:
        candidates = find_candidates_auto(
            record["sequence"],
            GUIDE_SEQUENCE,
            max_mismatches=MAX_MISMATCHES,
        )
        total_candidates += len(candidates)
        print(f"Sequence {record['id']}: {len(candidates)} candidate(s)")
        for candidate in candidates:
            print(f"  {candidate}")

    print(f"\nTotal candidates found: {total_candidates}")


if __name__ == "__main__":
    main()
