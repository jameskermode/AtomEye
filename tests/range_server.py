#!/usr/bin/env python3
"""A web server for the tests that gives the part of a file that is asked
for ("Range: bytes=a-b"), which Python's own http.server does not.

    range_server.py directory [log]

It listens on a port of its choosing on 127.0.0.1 and says which as
http.server does ("Serving HTTP on 127.0.0.1 port N"). Each answer is a
line in the log: the path, the status and how many bytes were sent.
"""
import email.utils
import http.server
import os
import re
import socketserver
import sys


class Handler(http.server.BaseHTTPRequestHandler):
    protocol_version = "HTTP/1.1"
    directory = "."
    log = None

    def log_message(self, *args):
        pass

    def note(self, status, sent):
        if self.log:
            with open(self.log, "a") as f:
                f.write("%s %d %d\n" % (self.path, status, sent))

    def answer(self, body):
        path = self.path.split("?")[0].split("#")[0].lstrip("/")
        full = os.path.join(self.directory, path)
        if ".." in path.split("/") or not os.path.isfile(full):
            self.send_response(404)
            self.send_header("Content-Length", "0")
            self.end_headers()
            self.note(404, 0)
            return
        size = os.path.getsize(full)
        first, last, status = 0, size - 1, 200
        m = re.match(r"bytes=(\d+)-(\d*)$", self.headers.get("Range", ""))
        if m and int(m.group(1)) < size:
            first = int(m.group(1))
            if m.group(2):
                last = min(int(m.group(2)), size - 1)
            status = 206
        self.send_response(status)
        self.send_header("Accept-Ranges", "bytes")
        self.send_header("Content-Length", str(last - first + 1))
        self.send_header("Last-Modified",
                         email.utils.formatdate(os.path.getmtime(full), usegmt=True))
        # (the time above is in whole seconds: a file written again within
        # one is another by this)
        self.send_header("ETag", '"%d-%d"' % (os.stat(full).st_mtime_ns, size))
        if status == 206:
            self.send_header("Content-Range", "bytes %d-%d/%d" % (first, last, size))
        self.end_headers()
        sent = 0
        if body:
            with open(full, "rb") as f:
                f.seek(first)
                left = last - first + 1
                while left > 0:
                    piece = f.read(min(left, 1 << 16))
                    if not piece:
                        break
                    self.wfile.write(piece)
                    left -= len(piece)
                    sent += len(piece)
        self.note(status, sent)

    def do_GET(self):
        self.answer(True)

    def do_HEAD(self):
        self.answer(False)


class Server(http.server.ThreadingHTTPServer):
    def server_bind(self):
        # (not HTTPServer's, which asks for the name of the host and on
        # some systems waits many seconds for the answer)
        socketserver.TCPServer.server_bind(self)
        self.server_name, self.server_port = self.server_address[:2]


if __name__ == "__main__":
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    Handler.directory = sys.argv[1]
    Handler.log = sys.argv[2] if len(sys.argv) > 2 else None
    server = Server(("127.0.0.1", 0), Handler)
    print("Serving HTTP on 127.0.0.1 port %d" % server.server_address[1], flush=True)
    server.serve_forever()
