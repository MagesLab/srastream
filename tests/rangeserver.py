"""A tiny threaded HTTP server with Range support and fault injection, for fetch tests.

Faults (set on ``RangeServer.faults``):
  drop_prob       probability that a response is cut off half-way (connection closed)
  slow            seconds to sleep per 64 KiB sent
  short_first     the first N ranged responses send fewer bytes than announced
  bad_range_first the first N ranged responses announce a wrong Content-Range
  error_first     the first N requests get HTTP 503
  no_range        ignore Range headers (always 200 with the whole file)
  corrupt_first   the first N ranged responses flip a byte (detected by md5 only)
  trickle_first   the first N ranged responses send 64 bytes every 0.2 s (a stalled connection
                  that never times out)
  change_after    after N ranged responses, the files in ``RangeServer.next_files`` replace
                  their current versions (new ETag and Last-Modified)
  sdl_incomplete_first  the first N /sdl responses announce more bytes than they send
Every file has an ETag and a Last-Modified (changing with ``set_file``); ``If-Range`` is
honoured (a stale validator gets the whole file with HTTP 200).
Routes: ``/<name>`` serves files registered in ``RangeServer.files``; ``/sdl`` serves
``RangeServer.sdl_json``.
"""

from __future__ import annotations

import random
import re
import threading
import time
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer


class _Handler(BaseHTTPRequestHandler):
    protocol_version = "HTTP/1.1"

    def log_message(self, *a):  # quiet
        pass

    def _take(self, key):
        srv = self.server.owner
        with srv.lock:
            n = srv.faults.get(key, 0)
            if n > 0:
                srv.faults[key] = n - 1
                return True
        return False

    def do_GET(self):  # noqa: N802
        srv = self.server.owner
        with srv.lock:
            srv.requests.append((self.path, self.headers.get("Range")))
            srv.if_ranges.append(self.headers.get("If-Range"))
        path = self.path.split("?")[0]
        if path == "/sdl":
            body = srv.sdl_json.encode()
            self.send_response(200)
            self.send_header("Content-Type", "application/json")
            self.send_header("Content-Length", str(len(body) + (100 if self._take("sdl_incomplete_first") else 0)))
            self.end_headers()
            self.wfile.write(body)
            self.close_connection = True
            return
        name = path.lstrip("/")
        with srv.lock:
            data = srv.files.get(name)
            etag, lastmod = srv.meta.get(name, ('"0"', "Thu, 01 Jan 2026 00:00:00 GMT"))
        if data is None:
            self.send_error(404)
            return
        if self._take("error_first"):
            self.send_error(503)
            return
        rng = self.headers.get("Range")
        m = re.match(r"bytes=(\d+)-(\d*)$", rng or "")
        ir = self.headers.get("If-Range")
        if ir is not None and ir not in (etag, lastmod):
            m = None  # stale validator: the whole (new) object
        if not m or srv.faults.get("no_range"):
            start, end, status = 0, len(data) - 1, 200
        else:
            start = int(m.group(1))
            end = min(int(m.group(2)) if m.group(2) else len(data) - 1, len(data) - 1)
            status = 206
        body = data[start:end + 1]
        announced = len(body)
        if status == 206 and self._take("corrupt_first") and body:
            body = bytes([body[0] ^ 0xFF]) + body[1:]
        if status == 206 and self._take("short_first"):
            body = body[: len(body) // 2]
        self.send_response(status)
        self.send_header("Content-Length", str(announced))
        if status == 206:
            cr_start = start + (1 if self._take("bad_range_first") else 0)
            self.send_header("Content-Range", "bytes %d-%d/%d" % (cr_start, end, len(data)))
        self.send_header("Accept-Ranges", "bytes")
        self.send_header("ETag", etag)
        self.send_header("Last-Modified", lastmod)
        self.end_headers()
        if status == 206:
            with srv.lock:
                srv.ranged += 1
                if srv.faults.get("change_after") and srv.ranged >= srv.faults["change_after"]:
                    srv.faults["change_after"] = 0
                    for k, v in srv.next_files.items():
                        srv.set_file(k, v)
        trickle = status == 206 and self._take("trickle_first")
        drop_at = None
        if srv.faults.get("drop_prob") and srv.rng.random() < srv.faults["drop_prob"]:
            drop_at = len(body) // 2
        sent = 0
        step = 64 << 10
        try:
            while sent < len(body):
                if drop_at is not None and sent >= drop_at:
                    self.close_connection = True
                    return
                if trickle:
                    chunk = body[sent:sent + 64]
                    self.wfile.write(chunk)
                    self.wfile.flush()
                    sent += len(chunk)
                    time.sleep(0.2)
                    continue
                chunk = body[sent:sent + step]
                self.wfile.write(chunk)
                sent += len(chunk)
                if srv.faults.get("slow"):
                    time.sleep(srv.faults["slow"])
        except (BrokenPipeError, ConnectionResetError, OSError):
            return
        if len(body) != announced:
            self.close_connection = True


class RangeServer:
    def __init__(self, seed=0):
        self.files = {}
        self.meta = {}
        self.next_files = {}
        self.version = 0
        self.ranged = 0
        self.sdl_json = "{}"
        self.faults = {}
        self.requests = []
        self.if_ranges = []
        self.lock = threading.Lock()
        self.rng = random.Random(seed)
        self.httpd = ThreadingHTTPServer(("127.0.0.1", 0), _Handler)
        self.httpd.daemon_threads = True
        self.httpd.owner = self
        self.thread = threading.Thread(target=self.httpd.serve_forever, daemon=True)
        self.thread.start()

    def set_file(self, name, data):
        """Register or replace a file (new ETag and Last-Modified). Call with the lock held
        or before requests are made."""
        self.version += 1
        self.files[name] = data
        self.meta[name] = ('"v%d-%d"' % (self.version, len(data)),
                           time.strftime("%a, %d %b %Y %H:%M:%S GMT", time.gmtime(1.7e9 + self.version * 3600)))

    @property
    def url(self):
        return "http://127.0.0.1:%d" % self.httpd.server_address[1]

    def close(self):
        self.httpd.shutdown()
        self.httpd.server_close()
