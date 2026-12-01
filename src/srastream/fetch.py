"""``srastream fetch``: resumable, parallel (HTTP Range) download of an SRA run's .sra file.

Resolution: NCBI's SDL API (the service prefetch uses) lists the run's files and their
locations. Only locations that SDL lists without ``payRequired`` and
``rehydrationRequired`` are selected; others are skipped. ``--source aws`` the AWS Open Data copy
(``sra-pub-run-odp``), ``--source ncbi`` NCBI's own servers, ``--source auto`` (default)
AWS and, if that location is missing or fails persistently (HTTP errors such as 403/404
or connection failures after the per-request retries, or an md5 mismatch), NCBI. The
normalized (full quality) .sra is preferred; SRA Lite only with ``--allow-lite``.

Download: the file is split into segments fetched by N worker threads with Range
requests and written with ``pwrite`` into ``<ACC>.sra.part``. A segment is recorded as
done in ``<ACC>.sra.part.progress.json`` (atomic replace) only after its bytes are
fsynced, so that after a SIGKILL a rerun repeats at most the segments in flight. The progress
file also records the ETag/Last-Modified of the object (resumed requests carry
``If-Range``; a changed object restarts the download) and any md5 mismatches. A
connection slower than ``--min-speed`` over ``--min-speed-time`` is dropped and the
request resumed from where it stopped. At the end the size and md5 are checked and the
file is renamed to ``DIR/<ACC>/<ACC>.sra`` -- the layout of a prefetch output directory,
which ``srastream dump`` accepts. One fetch per ``DIR/<ACC>`` at a time (lock).

Proxies come from the environment (``HTTPS_PROXY``/``https_proxy``, ``NO_PROXY``); a CA
bundle from ``SSL_CERT_FILE``, ``REQUESTS_CA_BUNDLE`` or ``CURL_CA_BUNDLE``.
"""

from __future__ import annotations

import hashlib
import http.client
import json
import os
import re
import shutil
import socket
import ssl
import threading
import time
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path

from . import __version__
from .util import (FileLock, SrastreamError, UsageError, abort_run, atomic_write_json, describe_oserror, drop_page_cache,
                   fsync_dir, human_bytes, human_duration, log, read_json, test_hook)

SDL_URL = "https://trace.ncbi.nlm.nih.gov/Traces/sdl/2/retrieve"
USER_AGENT = "srastream/%s (+https://github.com/MagesLab/srastream; python-urllib)" % __version__
SEGMENT = int(os.environ.get("SRASTREAM_SEGMENT_BYTES", 64 << 20))
RETRY_BASE = float(os.environ.get("SRASTREAM_RETRY_BASE", "0.25"))
TIMEOUT = 60
MAX_ATTEMPTS = 10
SOURCES = ("auto", "aws", "ncbi")
MIN_SPEED = 100_000      # bytes/s per connection (--min-speed)
MIN_SPEED_TIME = 60      # seconds (--min-speed-time)
PROGRESS_RESET = 1 << 20  # an attempt that got this far resets the retry count of its request
LOCK_NAME = ".srastream-fetch.lock"
ACC_RE = re.compile(r"^[SED]RR\d+$")
OTHER_ACC_RE = re.compile(r"^([SED]R[APXS]|GS[EM]|PRJ[A-Z]{1,2}|SAM[A-Z]{1,2})\d+$")


def check_accession(accession: str) -> str:
    """The run accession, upper-cased, or SrastreamError with what to give instead."""
    acc = str(accession).strip().upper()
    if ACC_RE.match(acc):
        return acc
    if OTHER_ACC_RE.match(acc):
        raise UsageError("%s is not a run accession: fetch takes a run accession (SRR, ERR or DRR followed by "
                         "digits). Studies, samples and experiments (SRP/SRS/SRX, ERP/ERS/ERX, GSE/GSM, PRJ..., "
                         "SAM...) can hold several runs; look up their run accessions first (e.g. in the SRA "
                         "Run Selector or with 'esearch -db sra -query %s | efetch -format runinfo')." % (
                             accession, acc))
    raise UsageError("invalid accession %r: fetch takes a run accession (SRR, ERR or DRR followed by digits, "
                     "e.g. SRR23997135)" % accession)


# --------------------------------------------------------------------------- HTTP

def _ssl_context():
    cafile = None
    for var in ("SSL_CERT_FILE", "REQUESTS_CA_BUNDLE", "CURL_CA_BUNDLE"):
        v = os.environ.get(var)
        if v and os.path.isfile(v):
            cafile = v
            break
    ctx = ssl.create_default_context()
    if cafile:
        ctx.load_verify_locations(cafile=cafile)
    return ctx


def _opener():
    return urllib.request.build_opener(urllib.request.ProxyHandler(),  # proxies from the environment
                                       urllib.request.HTTPSHandler(context=_ssl_context()))


def _request(url, headers=None, method="GET", timeout=TIMEOUT):
    h = {"User-Agent": USER_AGENT}
    h.update(headers or {})
    return _opener().open(urllib.request.Request(url, headers=h, method=method), timeout=timeout)


# --------------------------------------------------------------------------- SDL

def query_sdl(accession: str) -> dict:
    base = os.environ.get("SRASTREAM_SDL_URL", SDL_URL)
    url = "%s?%s" % (base, urllib.parse.urlencode({"acc": accession, "accept-alternate-locations": "yes"}))
    last = None
    for attempt in range(1, 6):
        try:
            with _request(url) as r:
                return json.loads(r.read().decode())
        except (urllib.error.URLError, OSError, ValueError, http.client.HTTPException) as e:
            last = e
            log.warning("SDL query failed (attempt %d/5): %s", attempt, e or type(e).__name__)
            time.sleep(min(30.0, 2 ** attempt * RETRY_BASE * 4))
    raise SrastreamError("cannot query NCBI SDL for %s: %s" % (accession, last or type(last).__name__))


def _location_source(loc: dict):
    """'aws' (AWS Open Data copy), 'ncbi' (NCBI's own servers, what prefetch uses
    outside the cloud) or None (no link, payment, cold storage or another service)."""
    link = loc.get("link") or ""
    if not link or loc.get("payRequired") or loc.get("rehydrationRequired") or loc.get("ceRequired"):
        return None
    if loc.get("service") == "s3":
        return "aws"
    if loc.get("service") == "ncbi":
        return "ncbi"
    return None


def _sra_file_kind(f: dict, names) -> "str | None":
    """'normalized' or 'lite' for the run's own archive files as SDL names them (``ACC`` or
    ``ACC.sra``; ``ACC.lite`` or ``ACC.sralite``), None for other files of type ``sra``
    (such as ``ACC.sraalign``, which is a different file with different content)."""
    name = str(f.get("name", ""))
    for acc in names:
        if name in (acc + ".lite", acc + ".sralite"):
            return "lite"
        if name in (acc, acc + ".sra"):
            return "lite" if f.get("noqual") else "normalized"
    return None


def choose_locations(sdl: dict, accession: str, allow_lite: bool = False, source: str = "auto") -> list:
    """The locations to download from (none with payRequired/rehydrationRequired), in the
    order to try them: the normalized .sra (SRA Lite only with ``allow_lite`` and if no
    normalized file is available from the sources allowed), from AWS Open Data (``sra-pub-run-odp`` first) and then NCBI
    (``source='auto'``), or from the one source given. Each entry:
    {url, size, md5, lite, service, source, name}."""
    if source not in SOURCES:
        raise UsageError("--source must be one of %s" % ", ".join(SOURCES))
    results = sdl.get("result") or []
    res = next((r for r in results if r.get("bundle") == accession), results[0] if results else None)
    if res is None:
        raise SrastreamError("SDL returned no result for %s" % accession)
    if int(res.get("status", 0)) != 200:
        raise SrastreamError("SDL: %s: status %s (%s)" % (accession, res.get("status"), res.get("msg")))
    candidates = []
    for f in res.get("files") or []:
        if f.get("type") != "sra":
            continue
        kind = _sra_file_kind(f, {accession, res.get("bundle") or accession})
        if kind is None:
            # e.g. ACC.sraalign: the submitted aligned archive, another file than the run's .sra
            log.debug("SDL: skipping %s (not the run's normalized or Lite .sra)", f.get("name"))
            continue
        lite = kind == "lite"
        if lite and not allow_lite:
            continue
        for loc in f.get("locations") or []:
            src = _location_source(loc)
            if src is None or (source != "auto" and src != source):
                continue
            rank = (1 if lite else 0, 0 if src == "aws" else 1, 0 if "sra-pub-run-odp" in loc["link"] else 1)
            candidates.append((rank, {
                "url": loc["link"], "size": int(f["size"]) if f.get("size") is not None else None,
                "md5": f.get("md5"), "lite": lite, "service": loc.get("service"), "source": src,
                "name": f.get("name")}))
    if not candidates:
        kinds = []
        for f in res.get("files") or []:
            if f.get("type") != "sra":
                continue
            for loc in f.get("locations") or []:
                flags = [k for k in ("payRequired", "rehydrationRequired", "ceRequired") if loc.get(k)]
                kinds.append("%s/%s%s" % (f.get("name"), loc.get("service"), "(" + ",".join(flags) + ")" if flags else ""))
        raise SrastreamError("no location without payRequired/rehydrationRequired for the %s .sra of %s%s "
                             "(available: %s)%s" % (
            "normalized" if not allow_lite else "normalized or lite", accession,
            "" if source == "auto" else " from %s" % source, "; ".join(kinds) or "none",
            "" if allow_lite else "; --allow-lite would accept SRA Lite (constant qualities)"))
    candidates.sort(key=lambda c: c[0])
    best_lite = candidates[0][1]["lite"]
    return [c for _, c in candidates if c["lite"] == best_lite]


def choose_location(sdl: dict, accession: str, allow_lite: bool = False, source: str = "auto") -> dict:
    """The first location ``choose_locations`` would try."""
    return choose_locations(sdl, accession, allow_lite, source)[0]


# --------------------------------------------------------------------------- download

class _Retry(Exception):
    """A request failed in a way worth retrying (dropped, short or garbled response)."""


class _TooSlow(_Retry):
    """The connection stayed below --min-speed for --min-speed-time."""


class _Stopped(Exception):
    """Another worker failed: stop at once."""


class _SourceFailed(SrastreamError):
    """The location failed persistently (HTTP errors, connection failures, Range ignored):
    another location of the same file may work."""


class _ObjectChanged(SrastreamError):
    """The object at the URL is not the one the partial download was made from."""


class _Md5Mismatch(SrastreamError):
    pass


def _validators(headers) -> dict:
    v = {}
    if headers.get("ETag"):
        v["etag"] = headers.get("ETag").strip()
    if headers.get("Last-Modified"):
        v["last_modified"] = headers.get("Last-Modified").strip()
    return v


def _changed(old: dict, new: dict) -> bool:
    """Whether two responses come from different versions of the object. Last-Modified
    decides when both have it (load-balanced servers may give the same file different
    ETags), else a strong ETag."""
    if not old or not new:
        return False
    if old.get("etag") and old.get("etag") == new.get("etag"):
        return False
    if old.get("last_modified") and new.get("last_modified"):
        return old["last_modified"] != new["last_modified"]
    if old.get("etag") and new.get("etag"):
        return old["etag"] != new["etag"]
    return False


def _if_range(v: dict):
    etag = v.get("etag")
    if etag and not etag.startswith("W/"):
        return etag
    return v.get("last_modified")


def _describe_change(url, old, new) -> str:
    return "the object at %s changed on the server (ETag %s -> %s, Last-Modified %s -> %s)" % (
        url, old.get("etag"), new.get("etag"), old.get("last_modified"), new.get("last_modified"))


class _Progress:
    """Finished segments of the .part file, persisted atomically after fsync, plus the
    validators (ETag/Last-Modified) per URL and the md5 mismatches seen."""

    def __init__(self, path: Path, meta: dict, done=None, validators=None, mismatches=None, guard=None, tmp=None):
        self.path = path
        self.meta = meta
        self.done = set(done or ())
        self.validators = dict(validators or {})
        self.mismatches = list(mismatches or [])
        self.lock = threading.Lock()
        self.guard = guard  # called right before the file is replaced (raises if our lock was taken over)
        self.tmp = tmp

    def save(self):
        d = dict(self.meta)
        d["segments_done"] = sorted(self.done)
        d["validators"] = self.validators
        d["md5_mismatches"] = self.mismatches
        atomic_write_json(self.path, d, tmp=self.tmp, before_replace=self.guard)

    def mark(self, seg):
        with self.lock:
            self.done.add(seg)
            self.save()

    def validator(self, url):
        with self.lock:
            return self.validators.get(url)

    def check_validator(self, url, got: dict):
        """Record the validators of the first response from ``url`` (persisted before any
        of its bytes count as done); raise _ObjectChanged if a later one differs."""
        if not got:
            return
        with self.lock:
            old = self.validators.get(url)
            if old is None:
                self.validators[url] = got
                self.save()
            elif _changed(old, got):
                raise _ObjectChanged(_describe_change(url, old, got))


def _head_size(url: str) -> int:
    """Total size from a ``Range: bytes=0-0`` probe (Content-Range), retried like segments."""
    last = None
    limit = MAX_ATTEMPTS
    for attempt in range(1, MAX_ATTEMPTS + 1):
        try:
            with _request(url, {"Range": "bytes=0-0"}) as r:
                cr = r.headers.get("Content-Range", "")
                m = re.match(r"bytes\s+0-0/(\d+)$", cr.strip())
                if r.status == 206 and m:
                    return int(m.group(1))
                cl = r.headers.get("Content-Length")
                if r.status == 200 and cl:
                    return int(cl)
                last = "no usable Content-Range/Content-Length (HTTP %d, %r)" % (r.status, cr)
        except urllib.error.HTTPError as e:
            last = e
            limit = MAX_ATTEMPTS if e.code >= 500 or e.code in (408, 429) else 3
        except (urllib.error.URLError, OSError, http.client.HTTPException, ValueError) as e:
            last = e
        if attempt >= limit:
            break
        log.warning("size probe of %s failed: %s; retrying (attempt %d/%d)", url, last, attempt, limit)
        time.sleep(min(60.0, 2 ** attempt * RETRY_BASE))
    raise _SourceFailed("cannot determine the size of %s: %s" % (url, last))


class _Downloader:
    def __init__(self, url, part: Path, size: int, progress: _Progress, connections: int,
                 min_speed: float = MIN_SPEED, min_speed_time: float = MIN_SPEED_TIME):
        self.url = url
        self.part = part
        self.size = size
        self.progress = progress
        self.connections = connections
        self.min_speed = min_speed
        self.min_speed_time = min_speed_time
        # a stalled socket counts as too slow after --min-speed-time, not only after TIMEOUT
        self.timeout = min(TIMEOUT, max(1.0, min_speed_time)) if min_speed > 0 else TIMEOUT
        self.if_range = True
        self.nseg = (size + SEGMENT - 1) // SEGMENT
        self.pending = [i for i in range(self.nseg) if i not in progress.done]
        self.lock = threading.Lock()
        self.error = None
        self.stop = threading.Event()
        self.bytes_now = 0

    def _next(self):
        with self.lock:
            if self.stop.is_set() or not self.pending:
                return None
            return self.pending.pop(0)

    def _read_into(self, r, fd, cur, end, seg_start):
        """Copy the response body to the file from ``cur[0]``, which follows the position
        (also when an exception interrupts the copy). Raises _TooSlow if the connection stays
        below --min-speed for --min-speed-time."""
        read = getattr(r, "read1", None) or r.read
        win_t, win_b = time.monotonic(), 0
        pos = cur[0]
        while pos <= end:
            if self.stop.is_set():
                raise _Stopped()
            buf = read(min(1 << 20, end + 1 - pos))
            if not buf:
                raise _Retry("connection closed at byte %d of segment %d-%d" % (pos, seg_start, end))
            try:
                n = os.pwrite(fd, buf, pos)
            except OSError as e:
                raise SrastreamError("cannot write %s: %s" % (self.part, describe_oserror(e)))
            if n != len(buf):
                raise SrastreamError("short write to %s" % self.part)
            pos += n
            cur[0] = pos
            win_b += n
            with self.lock:
                self.bytes_now += n
            test_hook("fetch_write")
            if self.min_speed > 0:
                now = time.monotonic()
                if now - win_t >= self.min_speed_time:
                    if win_b < self.min_speed * (now - win_t):
                        raise _TooSlow("%s/s over the last %.0f s, below --min-speed %s/s; reconnecting" % (
                            human_bytes(win_b / (now - win_t)), now - win_t, human_bytes(self.min_speed)))
                    win_t, win_b = now, 0

    def _fetch_segment(self, fd, seg):
        start = seg * SEGMENT
        end = min(self.size, start + SEGMENT) - 1
        pos = start
        attempt = 0
        while pos <= end:
            if self.stop.is_set():
                return False
            attempt += 1
            att_pos = pos
            cur = [pos]
            try:
                headers = {"Range": "bytes=%d-%d" % (pos, end)}
                known = self.progress.validator(self.url)
                ir = _if_range(known) if (known and self.if_range) else None
                if ir:
                    headers["If-Range"] = ir
                with _request(self.url, headers, timeout=self.timeout) as r:
                    got = _validators(r.headers)
                    if r.status == 200 and ir:
                        if _changed(known, got):
                            raise _ObjectChanged(_describe_change(self.url, known, got))
                        # If-Range not honoured although the object looks the same (e.g. ETags differing between
                        # servers behind a load balancer): carry on without it, comparing each response instead
                        log.warning("the server answered If-Range %s with the whole object although it looks "
                                    "unchanged; resuming without If-Range", ir)
                        self.if_range = False
                        raise _Retry("If-Range not honoured")
                    if r.status != 206:
                        raise _SourceFailed("server ignored the Range request (HTTP %d); cannot download in "
                                            "parallel or resume" % r.status)
                    self.progress.check_validator(self.url, got)
                    cr = r.headers.get("Content-Range", "")
                    m = re.match(r"bytes\s+(\d+)-(\d+)/(\d+|\*)", cr)
                    if not m or int(m.group(1)) != pos or int(m.group(2)) != end or (
                            m.group(3) != "*" and int(m.group(3)) != self.size):
                        raise _Retry("unexpected Content-Range %r for bytes %d-%d/%d" % (cr, pos, end, self.size))
                    self._read_into(r, fd, cur, end, start)
                    pos = cur[0]
                    extra = r.read(1)
                    if extra:
                        raise _Retry("server sent more bytes than requested for %d-%d" % (start, end))
                attempt = 0
            except _Stopped:
                return False
            except SrastreamError:
                raise
            except urllib.error.HTTPError as e:
                # client errors (403 forbidden, 404 ...) are almost always permanent
                limit = MAX_ATTEMPTS if e.code >= 500 or e.code in (408, 429) else 3
                if attempt >= limit:
                    raise _SourceFailed("segment %d (bytes %d-%d): giving up after %d attempts: %s" % (
                        seg, start, end, attempt, e))
                self._backoff(seg, e, pos, attempt, limit)
            except _TooSlow as e:
                pos = cur[0]
                if pos - att_pos >= PROGRESS_RESET:
                    attempt = 0
                if attempt >= MAX_ATTEMPTS:
                    raise SrastreamError("segment %d (bytes %d-%d): giving up after %d attempts: the connection "
                                         "stays too slow (%s)" % (seg, start, end, attempt, e))
                self._backoff(seg, e, pos, attempt, MAX_ATTEMPTS)
            except (_Retry, urllib.error.URLError, OSError, socket.timeout, ValueError,
                    http.client.HTTPException) as e:
                pos = cur[0]
                if pos - att_pos >= PROGRESS_RESET:
                    attempt = 0
                if attempt >= MAX_ATTEMPTS:
                    raise _SourceFailed("segment %d (bytes %d-%d): giving up after %d attempts: %s" % (
                        seg, start, end, attempt, e or type(e).__name__))
                self._backoff(seg, e, pos, attempt, MAX_ATTEMPTS)
        return True

    def _backoff(self, seg, e, pos, attempt, limit):
        wait = min(60.0, 2 ** attempt * RETRY_BASE)
        log.warning("segment %d: %s; retrying from byte %d in %.1fs (attempt %d/%d)", seg, e or type(e).__name__,
                    pos, wait, attempt, limit)
        self.stop.wait(wait)

    def _worker(self):
        fd = os.open(str(self.part), os.O_WRONLY)
        try:
            while True:
                seg = self._next()
                if seg is None:
                    return
                if not self._fetch_segment(fd, seg):
                    return
                os.fdatasync(fd)
                # the segment is on disk: its pages are clean, but they count against the job's memory cgroup
                # until the kernel gets round to reclaiming them, and a large archive is 40-50 GB
                start = seg * SEGMENT
                drop_page_cache(fd, start, min(SEGMENT, self.size - start))
                test_hook("segment_synced")
                self.progress.mark(seg)
        except BaseException as e:  # noqa: BLE001
            with self.lock:
                if self.error is None:
                    self.error = e
            self.stop.set()
        finally:
            os.close(fd)

    def run(self):
        threads = [threading.Thread(target=self._worker, name="dl-%d" % i, daemon=True)
                   for i in range(min(self.connections, max(1, len(self.pending))))]
        done0 = len(self.progress.done)
        have0 = sum(min(SEGMENT, self.size - s * SEGMENT) for s in self.progress.done)
        t0 = time.time()
        last = t0
        for t in threads:
            t.start()
        try:
            while any(t.is_alive() for t in threads):
                for t in threads:
                    t.join(0.5)
                now = time.time()
                if now - last >= 10:
                    last = now
                    got = self.bytes_now
                    rate = got / max(1e-9, now - t0)
                    have = have0 + got
                    log.info("downloaded %s / %s (%.1f%%), %s/s, ETA %s", human_bytes(have), human_bytes(self.size),
                             100.0 * have / self.size, human_bytes(rate),
                             human_duration((self.size - have) / rate) if rate > 0 else "?")
        except BaseException:
            self.stop.set()
            raise
        if self.error is not None:
            raise self.error if isinstance(self.error, SrastreamError) else SrastreamError(
                "%s: %s" % (type(self.error).__name__, self.error))
        dt = time.time() - t0
        log.info("downloaded %d segments (%s) in %s (%s/s); %d were done before", len(self.progress.done) - done0,
                 human_bytes(self.bytes_now), human_duration(dt), human_bytes(self.bytes_now / max(dt, 1e-9)), done0)


def _md5(path: Path) -> str:
    h = hashlib.md5()
    with open(path, "rb") as f:
        done = 0
        while True:
            b = f.read(8 << 20)
            if not b:
                break
            h.update(b)
            done += len(b)
            if done % (256 << 20) < len(b):  # what was read is not needed again (page cache, see util)
                drop_page_cache(f.fileno(), 0, done)
        drop_page_cache(f.fileno())
    return h.hexdigest()


def _repeated_mismatch(history, url):
    """The md5 a location delivered twice (deterministically wrong content), else None."""
    seen = {}
    for m in history:
        if m.get("url") == url and m.get("got"):
            seen[m["got"]] = seen.get(m["got"], 0) + 1
    bad = [g for g, n in seen.items() if n >= 2]
    return bad[0] if bad else None


def fetch(accession: str, outdir, connections: int = 8, url=None, md5=None, size=None,
          allow_lite: bool = False, source: str = "auto", min_speed: float = MIN_SPEED,
          min_speed_time: float = MIN_SPEED_TIME) -> int:
    # everything is checked before anything is created
    accession = check_accession(accession)
    if connections < 1:
        raise UsageError("--connections must be positive")
    if source not in SOURCES:
        raise UsageError("--source must be one of %s" % ", ".join(SOURCES))
    if min_speed < 0 or min_speed_time <= 0:
        raise UsageError("--min-speed must be >= 0 and --min-speed-time positive")
    if md5 is not None and not re.match(r"^[0-9a-fA-F]{32}$", md5):
        raise UsageError("--md5 must be 32 hex digits")
    if size is not None and size <= 0:
        raise UsageError("--size must be positive")
    md5 = md5.lower() if md5 else None
    if url is not None:
        if source != "auto":
            log.warning("--source %s is ignored with --url", source)
        cands = [{"url": url, "size": size, "md5": md5, "lite": False, "service": "given", "source": "--url",
                  "name": accession}]
    else:
        cands = choose_locations(query_sdl(accession), accession, allow_lite, source)
        for c in cands:
            if size is not None:
                c["size"] = size
            if md5:
                c["md5"] = md5
    for c in cands:
        if c["md5"] is not None and not re.match(r"^[0-9a-fA-F]{32}$", str(c["md5"])):
            raise SrastreamError("SDL gave an invalid md5 %r" % c["md5"])
        c["md5"] = c["md5"].lower() if c["md5"] else None
    d = Path(outdir).absolute() / accession
    created = not d.exists()
    d.mkdir(parents=True, exist_ok=True)
    wait = float(os.environ.get("SRASTREAM_LOCK_WAIT", "10"))
    while True:
        try:
            lock = FileLock(d / LOCK_NAME, "%s (download of %s)" % (d, accession), on_lost=abort_run).acquire(wait)
            break
        except FileNotFoundError:  # the directory was removed meanwhile
            d.mkdir(parents=True, exist_ok=True)
    try:
        return _fetch_locked(accession, d, cands, connections, min_speed, min_speed_time, lock)
    finally:
        lock.release(unlink=True)
        if created:  # a run refused early (e.g. not enough space) leaves no empty DIR/ACCESSION behind
            try:
                d.rmdir()  # only if empty
            except OSError:
                pass


def _fetch_locked(accession, d, cands, connections, min_speed, min_speed_time, lock):
    lite = cands[0]["lite"]
    final = d / (accession + (".sralite" if lite else ".sra"))
    part = final.with_name(final.name + ".part")
    prog_path = final.with_name(final.name + ".part.progress.json")
    for i, loc in enumerate(cands):
        nxt = cands[i + 1] if i + 1 < len(cands) else None
        log.info("%s: %s .sra from %s (%s), %s, md5 %s", accession, "lite" if loc["lite"] else "normalized",
                 loc["source"], loc["url"], human_bytes(loc["size"]) if loc["size"] else "size unknown",
                 loc["md5"] or "unknown")
        try:
            return _download(accession, loc, final, part, prog_path, connections, min_speed, min_speed_time, lock)
        except _SourceFailed as e:
            if nxt is None:
                raise SrastreamError("%s: %s location failed: %s" % (accession, loc["source"], e))
            log.warning("%s: the %s location failed persistently (%s); falling over to %s", accession,
                        loc["source"], e, nxt["source"])
        except _Md5Mismatch as e:
            if nxt is None:
                raise
            log.warning("%s; downloading again from %s", e, nxt["source"])
    raise SrastreamError("%s: no location left to try" % accession)  # pragma: no cover


def _remove_leftover_tmp(prog_path: Path) -> None:
    """Temporary progress files of runs killed while writing one."""
    for q in prog_path.parent.glob(prog_path.name + ".tmp*"):
        try:
            q.unlink()
        except OSError:
            pass


def _download(accession, loc, final, part, prog_path, connections, min_speed, min_speed_time, lock) -> int:
    url, size, md5 = loc["url"], loc["size"], loc["md5"]
    if size is None:
        size = _head_size(url)
    if final.exists():
        if final.stat().st_size != size:
            raise SrastreamError("%s exists but has %d bytes, expected %d; remove it to download again" % (
                final, final.stat().st_size, size))
        if md5:
            log.info("%s already exists with the expected size (%s); checking its md5 ...", final,
                     human_bytes(size))
            got = _md5(final)
            if got != md5:
                raise SrastreamError("%s exists with the expected size but its md5 is %s, expected %s; remove it to "
                                     "download again" % (final, got, md5))
            log.info("md5 ok (%s); nothing to do", md5)
        else:
            log.info("%s already exists with the expected size (%s; no md5 known); nothing to do", final,
                     human_bytes(size))
        # a run killed between the rename and the removal of the progress file leaves it behind
        for leftover in (prog_path, part):
            try:
                leftover.unlink()
                log.info("removed %s left by an earlier run", leftover.name)
            except FileNotFoundError:
                pass
        _remove_leftover_tmp(prog_path)
        return 0
    meta = {"format": 2, "accession": accession, "size": size, "md5": md5, "segment": SEGMENT}
    old = None
    if prog_path.exists():
        try:
            old = read_json(prog_path)
        except (OSError, ValueError) as e:
            log.warning("cannot read %s (%s); starting over", prog_path, e)
    history = list(old.get("md5_mismatches") or []) if old else []
    for m in history:
        log.warning("an earlier download of %s from %s did not match its md5 (got %s, expected %s, %s)", accession,
                    m.get("source"), m.get("got"), m.get("expected"), m.get("time"))
    bad = _repeated_mismatch(history, url)
    if bad:
        raise _Md5Mismatch("%s: %s delivered the same wrong content twice (md5 %s, expected %s); not downloading "
                           "it again. Delete %s to try anyway." % (accession, url, bad, md5, prog_path))
    done, validators = set(), {}
    if old is not None and part.exists():
        same = all(old.get(k) == meta[k] for k in ("size", "segment")) and (
            old.get("md5") == md5 or md5 is None or old.get("md5") is None)
        # the bytes of another URL count only if the md5 known for both says it is the same file; without an
        # md5, only the same URL is resumed (its ETag/Last-Modified tell whether the object changed)
        same_url = old.get("url") == url
        same_md5 = md5 is not None and old.get("md5") == md5
        if same and part.stat().st_size == size and (same_url or same_md5):
            done = set(int(x) for x in old.get("segments_done", []))
            validators = dict(old.get("validators") or {})
            if done:
                log.info("resuming: %d of %d segments already downloaded%s", len(done),
                         (size + SEGMENT - 1) // SEGMENT,
                         "" if same_url else
                         " (from %s; same file: size and md5 identical)" % old.get("source", old.get("url")))
        elif same and part.stat().st_size == size:
            log.warning("the partial download came from another URL (%s) and no md5 is known for both to tell "
                        "whether it is the same file; starting over", old.get("url"))
        else:
            log.warning("existing partial download does not match (size/md5/segment); starting over")
    # free space first, before anything is (re)allocated
    need = size - sum(min(SEGMENT, size - s * SEGMENT) for s in done)
    free = shutil.disk_usage(str(final.parent)).free
    if not done and part.exists():
        free += part.stat().st_blocks * 512  # discarded below
    if free < need:
        raise SrastreamError("not enough free space in %s: need %s more, %s free" % (
            final.parent, human_bytes(need), human_bytes(free)))
    if not done:
        lock.check()  # the .part may be another holder's now (this one's lock was taken over)
        _new_part(part, size)
    meta.update(url=url, source=loc["source"])
    progress = _Progress(prog_path, meta, done, validators, history, guard=lock.check,
                         tmp=prog_path.with_name("%s.tmp.%s" % (prog_path.name, lock.token.rsplit("-", 1)[-1])))
    progress.save()
    fsync_dir(final.parent)
    for restart in range(3):
        try:
            _Downloader(url, part, size, progress, connections, min_speed, min_speed_time).run()
            break
        except _ObjectChanged as e:
            lock.check()  # before discarding the .part: after a take-over it is another holder's
            log.warning("%s; starting the download over", e)
            with progress.lock:
                progress.done.clear()
                progress.validators.pop(url, None)
                _new_part(part, size)
                progress.save()
    else:
        raise _SourceFailed("the object at %s keeps changing" % url)
    nseg = (size + SEGMENT - 1) // SEGMENT
    if len(progress.done) != nseg:
        raise SrastreamError("download incomplete (%d segments missing)" % (nseg - len(progress.done)))
    if part.stat().st_size != size:
        raise SrastreamError("%s has %d bytes, expected %d" % (part, part.stat().st_size, size))
    if md5:
        log.info("checking md5 ...")
        got = _md5(part)
        if got != md5:
            # the data is wrong somewhere: remove it, but keep a record (the next attempt reports it, and a
            # location that delivers the same wrong content twice is not downloaded from again)
            progress.mismatches.append({"time": time.strftime("%Y-%m-%dT%H:%M:%S"), "url": url,
                                        "source": loc["source"], "got": got, "expected": md5})
            progress.done.clear()
            progress.validators.clear()
            progress.save()
            part.unlink()
            fsync_dir(final.parent)
            raise _Md5Mismatch("md5 mismatch for %s from %s: got %s, expected %s; partial download removed "
                               "(recorded in %s)" % (accession, loc["source"], got, md5, prog_path))
        log.info("md5 ok (%s)", md5)
    else:
        log.warning("no md5 known; only the size was checked")
    test_hook("before_rename")
    lock.check()  # a run whose lock was taken over does not put its file into place
    os.replace(str(part), str(final))
    test_hook("renamed")
    prog_path.unlink()
    _remove_leftover_tmp(prog_path)
    fsync_dir(final.parent)
    log.info("%s: %s (%s) from %s", accession, final, human_bytes(size), loc["source"])
    return 0


def _new_part(part: Path, size: int) -> None:
    """An empty sparse .part of ``size`` bytes (any old content discarded)."""
    with open(part, "wb") as f:
        f.truncate(size)
        os.fsync(f.fileno())
