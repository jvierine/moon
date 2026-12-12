"""Local preview server for the globe viewer.

Serves OUT_DIR; paths missing there (tile pyramids) are fetched from UPSTREAM, the base URL of
a deployed copy. PUT /label-edits.json, which the label editor sends, writes EDITS_FILE (the
repository's data/label-edits.json), so edits can be reviewed with git diff and committed.

usage: python serve.py OUT_DIR UPSTREAM EDITS_FILE [PORT]
"""
import http.server, json, os, sys, urllib.request

out, upstream, edits = sys.argv[1], sys.argv[2].rstrip('/'), sys.argv[3]
port = int(sys.argv[4]) if len(sys.argv) > 4 else 8765


class Handler(http.server.SimpleHTTPRequestHandler):
    def __init__(self, *a, **k):
        super().__init__(*a, directory=out, **k)

    def do_GET(self):
        path = self.path.split('?')[0]
        if path.lstrip('/') and not os.path.exists(os.path.join(out, path.lstrip('/'))):
            try:
                with urllib.request.urlopen(upstream + path, timeout=30) as r:
                    body = r.read()
                self.send_response(200)
                self.send_header('Content-Type', r.headers.get('Content-Type', 'application/octet-stream'))
                self.send_header('Content-Length', str(len(body)))
                self.end_headers()
                self.wfile.write(body)
            except Exception:
                self.send_error(404)
            return
        super().do_GET()

    def do_PUT(self):
        if self.path.split('?')[0] != '/label-edits.json':
            return self.send_error(405)
        body = self.rfile.read(int(self.headers['Content-Length']))
        json.loads(body)  # refuse anything that is not JSON
        for path in (edits, os.path.join(out, 'label-edits.json')):
            with open(path, 'wb') as f:
                f.write(body)
        self.send_response(204)
        self.end_headers()


http.server.ThreadingHTTPServer(('127.0.0.1', port), Handler).serve_forever()
