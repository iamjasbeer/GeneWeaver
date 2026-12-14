import io
import json

from app.server import GeneWeaverRequestHandler


class _DummySocket:
    def __init__(self, raw_request: bytes):
        self._rfile = io.BytesIO(raw_request)
        self._wfile = io.BytesIO()

    def makefile(self, mode: str, *args, **kwargs):
        if "r" in mode:
            return self._rfile
        return self._wfile

    def sendall(self, data: bytes) -> None:
        self._wfile.write(data)


def _dispatch(method: str, path: str, body: dict | None = None) -> tuple[int, dict[str, str], bytes]:
    payload_bytes = json.dumps(body).encode("utf-8") if body is not None else b""
    headers = [f"{method} {path} HTTP/1.1", "Host: localhost"]
    if body is not None:
        headers.append("Content-Type: application/json")
        headers.append(f"Content-Length: {len(payload_bytes)}")
    raw_http = ("\r\n".join(headers) + "\r\n\r\n").encode("utf-8") + payload_bytes

    sock = _DummySocket(raw_http)
    GeneWeaverRequestHandler(sock, ("127.0.0.1", 0), None)

    raw_response = sock._wfile.getvalue()
    head, _, resp_body = raw_response.partition(b"\r\n\r\n")
    lines = head.decode("utf-8").split("\r\n")
    status = int(lines[0].split(" ")[1])
    resp_headers = {}
    for line in lines[1:]:
        if ":" in line:
            k, v = line.split(":", 1)
            resp_headers[k.strip().lower()] = v.strip()
    return status, resp_headers, resp_body


def test_health_and_sample_endpoints():
    status, _, body = _dispatch("GET", "/api/health")
    assert status == 200
    health = json.loads(body)
    assert health["status"] == "ok"
    assert "cpu" in health["backends"]

    status, _, body = _dispatch("GET", "/api/sample")
    assert status == 200
    sample = json.loads(body)
    assert sample["filename"] == "sample.fasta"
    assert ">sequence_1" in sample["fasta"]


def test_static_ui_and_path_traversal_guard():
    status, headers, body = _dispatch("GET", "/")
    assert status == 200
    assert "text/html" in headers["content-type"]
    assert b"GeneWeaver" in body

    status, _, _ = _dispatch("GET", "/../main.py")
    assert status == 403


def test_scan_and_benchmark_endpoints():
    status, _, body = _dispatch(
        "POST",
        "/api/scan",
        {
            "fasta": ">s1\nATGCGTAGG",
            "guide": "ATGCGT",
            "max_mismatches": 0,
            "require_pam": True,
            "backend": "cpu",
        },
    )
    assert status == 200
    scan_report = json.loads(body)
    assert scan_report["totals"]["candidates"] == 1

    status, _, body = _dispatch(
        "POST",
        "/api/benchmark",
        {
            "num_records": 2,
            "sequence_length": 200,
            "guide": "ATGCGT",
            "include_dask": False,
        },
    )
    assert status == 200
    bench_report = json.loads(body)
    assert bench_report["config"]["total_bases"] == 400
