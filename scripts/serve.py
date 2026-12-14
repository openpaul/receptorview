"""Serve web/ for local use, telling the browser to revalidate every file.

`python -m http.server` sends no cache headers, so browsers reuse an old .wasm or worker after a
rebuild (a new page then runs against an old WASM). `no-cache` makes them ask every time; unchanged
files still come back as 304.
"""
import functools
import http.server
import sys


class NoCache(http.server.SimpleHTTPRequestHandler):
    def end_headers(self):
        self.send_header("Cache-Control", "no-cache")
        super().end_headers()


if __name__ == "__main__":
    port = int(sys.argv[1]) if len(sys.argv) > 1 else 8000
    directory = sys.argv[2] if len(sys.argv) > 2 else "web"
    handler = functools.partial(NoCache, directory=directory)
    with http.server.ThreadingHTTPServer(("", port), handler) as httpd:
        print(f"receptorview on http://localhost:{port}/", flush=True)
        httpd.serve_forever()
