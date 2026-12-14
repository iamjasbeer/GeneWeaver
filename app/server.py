import importlib.util
import json
import mimetypes
from http import HTTPStatus
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from urllib.parse import urlparse

from app.benchmark import run_benchmarks
from app.cuda_engine import is_cuda_available
from app.scanner import scan_fasta_text

PROJECT_ROOT = Path(__file__).resolve().parent.parent
STATIC_DIR = PROJECT_ROOT / "src"
SAMPLE_FASTA_PATH = PROJECT_ROOT / "data" / "sample.fasta"
MAX_REQUEST_BYTES = 5 * 1024 * 1024  # 5 MB


def is_dask_available() -> bool:
    """Return True if dask.distributed is importable."""
    return importlib.util.find_spec("dask.distributed") is not None


class GeneWeaverRequestHandler(BaseHTTPRequestHandler):
    """HTTP handler serving the GeneWeaver UI and JSON scan/benchmark APIs."""

    server_version = "GeneWeaverHTTP/1.0"

    def log_message(self, format: str, *args) -> None:
        # Suppress noisy default stderr request logging during tests; override if needed.
        return

    def _send_json(self, status: int, payload: dict) -> None:
        body = json.dumps(payload).encode("utf-8")
        self.send_response(status)
        self.send_header("Content-Type", "application/json; charset=utf-8")
        self.send_header("Content-Length", str(len(body)))
        self.send_header("Cache-Control", "no-store")
        self.end_headers()
        self.wfile.write(body)

    def _read_json_body(self) -> dict:
        length_header = self.headers.get("Content-Length")
        if not length_header:
            return {}
        content_length = int(length_header)
        if content_length > MAX_REQUEST_BYTES:
            raise ValueError("Request payload exceeds maximum allowed size (5 MB).")
        raw = self.rfile.read(content_length)
        if not raw:
            return {}
        try:
            data = json.loads(raw.decode("utf-8"))
        except json.JSONDecodeError as exc:
            raise ValueError(f"Invalid JSON payload: {exc}") from exc
        if not isinstance(data, dict):
            raise ValueError("JSON request body must be an object.")
        return data

    def _serve_static(self, request_path: str) -> None:
        relative = "index.html" if request_path in ("", "/") else request_path.lstrip("/")
        candidate = (STATIC_DIR / relative).resolve()
        static_root = STATIC_DIR.resolve()

        if static_root not in candidate.parents and candidate != static_root:
            self._send_json(HTTPStatus.FORBIDDEN, {"error": "Access denied."})
            return

        if not candidate.is_file():
            self._send_json(HTTPStatus.NOT_FOUND, {"error": f"File not found: {relative}"})
            return

        mime_type, _ = mimetypes.guess_type(str(candidate))
        content_type = mime_type or "application/octet-stream"
        data = candidate.read_bytes()

        self.send_response(HTTPStatus.OK)
        self.send_header("Content-Type", f"{content_type}; charset=utf-8" if content_type.startswith("text/") or content_type == "application/javascript" else content_type)
        self.send_header("Content-Length", str(len(data)))
        self.end_headers()
        self.wfile.write(data)

    def do_GET(self) -> None:
        parsed = urlparse(self.path)
        path = parsed.path

        if path == "/api/health":
            self._send_json(
                HTTPStatus.OK,
                {
                    "status": "ok",
                    "cuda_available": is_cuda_available(),
                    "dask_available": is_dask_available(),
                    "backends": ["auto", "cpu", "cuda", "dask"],
                },
            )
            return

        if path == "/api/sample":
            if not SAMPLE_FASTA_PATH.is_file():
                self._send_json(HTTPStatus.NOT_FOUND, {"error": "data/sample.fasta not found."})
                return
            self._send_json(
                HTTPStatus.OK,
                {
                    "filename": SAMPLE_FASTA_PATH.name,
                    "fasta": SAMPLE_FASTA_PATH.read_text(encoding="utf-8"),
                },
            )
            return

        if path.startswith("/api/"):
            self._send_json(HTTPStatus.NOT_FOUND, {"error": f"Unknown API route: {path}"})
            return

        self._serve_static(path)

    def do_POST(self) -> None:
        parsed = urlparse(self.path)
        path = parsed.path

        try:
            payload = self._read_json_body()
        except ValueError as exc:
            self._send_json(HTTPStatus.BAD_REQUEST, {"error": str(exc)})
            return

        if path == "/api/scan":
            self._handle_scan(payload)
            return

        if path == "/api/benchmark":
            self._handle_benchmark(payload)
            return

        self._send_json(HTTPStatus.NOT_FOUND, {"error": f"Unknown API route: {path}"})

    def _handle_scan(self, payload: dict) -> None:
        try:
            fasta = str(payload.get("fasta", ""))
            guide = str(payload.get("guide", ""))
            max_mismatches = int(payload.get("max_mismatches", 2))
            require_pam = bool(payload.get("require_pam", False))
            backend = str(payload.get("backend", "auto"))
            n_workers = max(1, min(8, int(payload.get("n_workers", 2))))
            scan_both_strands = bool(payload.get("scan_both_strands", False))

            report = scan_fasta_text(
                fasta_text=fasta,
                guide=guide,
                max_mismatches=max_mismatches,
                require_pam=require_pam,
                backend=backend,
                n_workers=n_workers,
                scan_both_strands=scan_both_strands,
            )
            self._send_json(HTTPStatus.OK, report)
        except ValueError as exc:
            self._send_json(HTTPStatus.BAD_REQUEST, {"error": str(exc)})
        except RuntimeError as exc:
            self._send_json(HTTPStatus.SERVICE_UNAVAILABLE, {"error": str(exc)})
        except Exception as exc:
            self._send_json(HTTPStatus.INTERNAL_SERVER_ERROR, {"error": f"Scan failed: {exc}"})

    def _handle_benchmark(self, payload: dict) -> None:
        try:
            num_records = max(1, min(20, int(payload.get("num_records", 4))))
            sequence_length = max(50, min(200000, int(payload.get("sequence_length", 10000))))
            guide = str(payload.get("guide", "ATGCGT"))
            max_mismatches = max(0, min(10, int(payload.get("max_mismatches", 2))))
            require_pam = bool(payload.get("require_pam", True))
            n_workers = max(1, min(8, int(payload.get("n_workers", 2))))
            include_dask = bool(payload.get("include_dask", False))

            report = run_benchmarks(
                num_records=num_records,
                sequence_length=sequence_length,
                guide=guide,
                max_mismatches=max_mismatches,
                require_pam=require_pam,
                n_workers=n_workers,
                include_dask=include_dask,
                include_cuda=True,
            )
            self._send_json(HTTPStatus.OK, report)
        except ValueError as exc:
            self._send_json(HTTPStatus.BAD_REQUEST, {"error": str(exc)})
        except Exception as exc:
            self._send_json(HTTPStatus.INTERNAL_SERVER_ERROR, {"error": f"Benchmark failed: {exc}"})


def create_server(host: str = "127.0.0.1", port: int = 8000) -> ThreadingHTTPServer:
    """Create a configured GeneWeaver ThreadingHTTPServer instance."""
    return ThreadingHTTPServer((host, port), GeneWeaverRequestHandler)


def serve(host: str = "127.0.0.1", port: int = 8000, open_browser: bool = False) -> None:
    """Start the GeneWeaver web server and block until interrupted."""
    server = create_server(host=host, port=port)
    actual_port = server.server_address[1]
    url = f"http://{host}:{actual_port}"
    print(f"GeneWeaver web server running at {url}")
    print("Press Ctrl+C to stop.")

    if open_browser:
        import webbrowser
        webbrowser.open(url)

    try:
        server.serve_forever()
    except KeyboardInterrupt:
        print("\nShutting down GeneWeaver web server...")
    finally:
        server.server_close()
