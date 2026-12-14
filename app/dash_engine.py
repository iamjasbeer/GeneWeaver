from dask.distributed import Client, LocalCluster

from app.cpu_engine import find_candidates, find_candidates_both_strands


def process_record(
    record,
    guide,
    max_mismatches=2,
    require_pam=False,
    scan_both_strands=False,
):
    """
    Process one FASTA record on a Dask worker.
    """
    sequence_id = record["id"]
    sequence = record["sequence"]

    if scan_both_strands:
        candidates = find_candidates_both_strands(
            sequence=sequence,
            guide=guide,
            max_mismatches=max_mismatches,
            require_pam=require_pam,
        )
    else:
        candidates = find_candidates(
            sequence=sequence,
            guide=guide,
            max_mismatches=max_mismatches,
            require_pam=require_pam,
        )

    return {
        "sequence_id": sequence_id,
        "sequence_length": len(sequence),
        "candidates": candidates,
    }


def scan_fasta_distributed(
    records,
    guide,
    max_mismatches=2,
    n_workers=2,
    require_pam=False,
    scan_both_strands=False,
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
        dashboard_address=None,
    )

    client = Client(cluster)

    try:
        futures = [
            client.submit(
                process_record,
                record,
                guide,
                max_mismatches,
                require_pam,
                scan_both_strands,
            )
            for record in records
        ]

        return client.gather(futures)

    finally:
        client.close()
        cluster.close()
