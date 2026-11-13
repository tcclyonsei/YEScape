"""Lightweight local documentation server for the YESCAPE documentation site.

Usage:
    python docs/serve.py [--port 8080] [--host 127.0.0.1]
"""
from __future__ import annotations

import argparse
from functools import partial
from http.server import HTTPServer, SimpleHTTPRequestHandler
from pathlib import Path

DOCS_DIR = Path(__file__).resolve().parent


def main():
    parser = argparse.ArgumentParser(description="Serve the YESCAPE documentation website locally.")
    parser.add_argument("--host", default="127.0.0.1", help="Host interface to bind (default: 127.0.0.1)")
    parser.add_argument("--port", type=int, default=8080, help="Port number (default: 8080)")
    args = parser.parse_args()

    handler = partial(SimpleHTTPRequestHandler, directory=str(DOCS_DIR))
    server = HTTPServer((args.host, args.port), handler)
    print(f"Serving YESCAPE documentation at http://{args.host}:{args.port}")
    try:
        server.serve_forever()
    except KeyboardInterrupt:
        print("\nShutting down documentation server.")
        server.server_close()


if __name__ == "__main__":
    main()
