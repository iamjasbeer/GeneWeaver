from app.parser import parse_fasta, parse_fasta_text


def test_parse_fasta(tmp_path):
    fasta_content = ">seq1\nATGCATGC\n>seq2\nTGCATGCA\n"
    fasta_file = tmp_path / "test.fasta"
    fasta_file.write_text(fasta_content)
    result = parse_fasta(fasta_file)
    assert len(result) == 2
    assert result[0]["id"] == "seq1"
    assert result[0]["sequence"] == "ATGCATGC"
    assert result[1]["id"] == "seq2"
    assert result[1]["sequence"] == "TGCATGCA"


def test_parse_fasta_text_headers_and_raw():
    records = parse_fasta_text(">rec1 Human sample\natgc\n>rec2\nGGCC\n")
    assert len(records) == 2
    assert records[0]["id"] == "rec1"
    assert records[0]["description"] == "Human sample"
    assert records[0]["sequence"] == "ATGC"

    raw = parse_fasta_text("atgc\nggcc")
    assert len(raw) == 1
    assert raw[0]["id"] == "sequence_1"
    assert raw[0]["sequence"] == "ATGCAGCC"[:-4] + "GGCC"
