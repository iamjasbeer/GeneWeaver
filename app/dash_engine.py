
from dask.distributed import Client, LocalCluster

from app.cpu_engine import find_candidates

def process_record(record, guide, max_mismatches):
    """
    Process one FASTA record on a Dask worker.
    """
    sequence_id = record["id"]
    sequence = record["sequence"]

    candidates = find_candidates(
        sequence=sequence,
        guide=guide,
        max_mismatches=max_mismatches
    )

    return {
        "sequence_id": sequence_id,
        "sequence_length": len(sequence),
        "candidates": candidates
    }

def scan_fasta_distributed(
    records,
    guide,
    max_mismatches=2,
    n_workers=2
):
    """
    Distribute FASTA record scanning across Dask workers.
    """

    if not records:
        return []

    cluster = LocalCluster(
        n_workers=n_workers,
        threads_per_worker=1,
        processes=True,
        dashboard_address=None
    )

    client = Client(cluster)

    try:
        # Submit one task for each FASTA record
        futures = [
            client.submit(
                process_record,
                record,
                guide,
                max_mismatches
            )
            for record in records
        ]

        # Collect results in submission order
        results = client.gather(futures)

        return results

    finally:
        client.close()
        cluster.close()