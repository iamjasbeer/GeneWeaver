import io
from Bio import SeqIO

from app.dna import normalize_sequence


def parse_fasta(file_path):
    """
    Read DNA sequences from a FASTA file.

    Args:
        file_path: Path to FASTA file.

    Returns:
        List of dictionaries containing sequence IDs, descriptions, and DNA.
    """
    sequences = []

    for record in SeqIO.parse(file_path, "fasta"):
        sequence = normalize_sequence(str(record.seq))
        description = record.description
        if description.startswith(record.id):
            description = description[len(record.id):].strip()

        sequences.append({
            "id": record.id,
            "description": description,
            "sequence": sequence,
        })

    return sequences


def parse_fasta_text(fasta_text: str):
    """
    Parse FASTA-formatted text into a list of sequence dictionaries.

    If no '>' header line is present, non-empty text is treated as a single
    raw DNA sequence named 'sequence_1'.
    """
    stripped = (fasta_text or "").strip()
    if not stripped:
        return []

    has_header = any(line.lstrip().startswith(">") for line in stripped.splitlines())
    if not has_header:
        return [{
            "id": "sequence_1",
            "description": "Raw sequence",
            "sequence": normalize_sequence(stripped),
        }]

    sequences = []
    handle = io.StringIO(stripped)
    for index, record in enumerate(SeqIO.parse(handle, "fasta"), start=1):
        sequence = normalize_sequence(str(record.seq))
        record_id = record.id or f"sequence_{index}"
        description = record.description
        if description.startswith(record_id):
            description = description[len(record_id):].strip()

        sequences.append({
            "id": record_id,
            "description": description,
            "sequence": sequence,
        })

    return sequences
