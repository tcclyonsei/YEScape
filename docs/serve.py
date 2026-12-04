"""Lightweight local documentation server for the YESCAPE documentation site.

Disables caching so edits to HTML/CSS/JS are immediately visible upon navigation.

Usage:
    python docs/serve.py [--port 8080] [--host 127.0.0.1]
"""
from __future__ import annotations

import argparse
from http.server import HTTPServer, SimpleHTTPRequestHandler
from pathlib import Path

DOCS_DIR = Path(__file__).resolve().parent


class NoCacheHTTPRequestHandler(SimpleHTTPRequestHandler):
    def __init__(self, *args, **kwargs):
        super().__init__(*args, directory=str(DOCS_DIR), **kwargs)

    def end_headers(self):
        self.send_header("Cache-Control", "no-cache, no-store, must-revalidate")
        self.send_header("Pragma", "no-cache")
        self.send_header("Expires", "0")
        super().end_headers()


def main():
    parser = argparse.ArgumentParser(description="Serve the YESCAPE documentation website locally.")
    parser.add_argument("--host", default="127.0.0.1", help="Host interface to bind (default: 127.0.0.1)")
    parser.add_argument("--port", type=int, default=8080, help="Port number (default: 8080)")
    args = parser.parse_args()

    server = HTTPServer((args.host, args.port), NoCacheHTTPRequestHandler)
    print(f"Serving YESCAPE documentation (no-cache) at http://{args.host}:{args.port}")
    try:
        server.serve_forever()
    except KeyboardInterrupt:
        print("\nShutting down documentation server.")
        server.server_close()


if __name__ == "__main__":
    main()
