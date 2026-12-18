import threading
from http.server import BaseHTTPRequestHandler, HTTPServer

from seqsniff_cal.reads import range_get

DATA = bytes(range(256)) * 400  # 102,400 bytes
calls: list[str] = []


class CutShort(BaseHTTPRequestHandler):
    """Serves byte ranges, but the first response drops the connection halfway."""

    def do_GET(self):
        start, end = (int(x) for x in self.headers["Range"].split("=")[1].split("-"))
        body = DATA[start : end + 1]
        calls.append(self.headers["Range"])
        self.send_response(206)
        self.send_header("Content-Length", str(len(body)))
        self.end_headers()
        self.wfile.write(body[: len(body) // 2] if len(calls) == 1 else body)
        self.close_connection = True

    def log_message(self, format, *args):  # noqa: A002 - silence request logging
        pass


def test_range_get_resumes_after_cut():
    srv = HTTPServer(("127.0.0.1", 0), CutShort)
    threading.Thread(target=srv.serve_forever, daemon=True).start()
    try:
        got = range_get(f"http://127.0.0.1:{srv.server_port}/f", 50_000)
    finally:
        srv.shutdown()
    assert got == DATA[:50_000]
    assert calls == ["bytes=0-49999", "bytes=25000-49999"]
