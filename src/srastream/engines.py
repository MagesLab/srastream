"""Conversion engines: one spot range of a local archive -> gzip members appended to the
partial output files in STAGING, streamed through FIFOs (no intermediate files).

* ``fg-sra``: ``fg-sra fastq --min-spot-id/--max-spot-id`` writes multi-threaded BGZF
  into one FIFO per requested slot; srastream copies the bytes into the partial files.
  Usable for a chunk only if every spot in it has the same layout, one or two
  non-empty biological reads, and (if a technical slot is requested) non-empty
  technical reads -- otherwise fg-sra would route or drop spots differently from
  fasterq-dump. Counts are checked against fg-sra's metrics and the layout scan, and
  every slot's output by its BGZF framing, its uncompressed size and its first and last
  record (``_check_slot_outputs``).
* ``fastq-dump``: ``fastq-dump -N/-X --split-files`` writes plain FASTQ per slot into
  FIFOs (unrequested slots go to /dev/null); srastream counts records and bases and
  feeds ``pigz`` (or zlib), whose output it appends to the partial files. Used for
  all other layouts; its output was byte-identical to fasterq-dump's, including the ``+`` lines, in our tests.

Only the srastream process itself ever writes partial files, so that a killed run is
not expected to leave a child appending to them behind the next run's back.
"""

from __future__ import annotations

import collections
import errno
import os
import select
import shutil
import struct
import subprocess
import threading
import time
import zlib
from pathlib import Path

from .util import (CacheBound, SrastreamError, StderrTail, describe_exit, describe_oserror, drop_page_cache,
                   enlarge_pipe, log, oom_kills, oom_note, popen, set_thread_name, terminate, test_fail, test_hook,
                   write_all)

# after the engine has exited, its relays only copy what is left in the FIFOs: if they have
# not finished after this long, something else holds a FIFO open (or the storage hangs)
RELAY_DRAIN_LIMIT = 300.0

BGZF_EOF = bytes.fromhex("1f8b08040000000000ff0600424302001b0003000000000000000000")
FGSRA_DEFLINE = "$ac.$si $sn length=$rl"


class ChunkMismatch(SrastreamError):
    """The engine's output for a chunk does not match the expected counts."""


class PartialWriter:
    """Append-only writer of one partial output file in STAGING.

    ``guard()`` is called before every write and truncation and may raise (the lock was
    lost: stop writing at once). The CRC-32 of the bytes appended since the last
    ``checkpoint()`` is kept, so that each chunk's bytes can be checked later. ``close()``
    waits for a write in progress, so that after it nothing more reaches the file through
    this writer."""

    CLOSE_WAIT = 5.0

    def __init__(self, path, size: int, guard=None):
        self.path = str(path)
        self.guard = guard
        self._mu = threading.Lock()
        self.fd = os.open(self.path, os.O_WRONLY | os.O_CREAT, 0o644)
        self.cache = CacheBound(self.fd, size)
        self.truncate(size)

    def truncate(self, size: int) -> None:
        """Back to ``size``: the size at the last checkpoint (or when opened)."""
        with self._mu:
            if self.fd is None:
                raise OSError(errno.EBADF, "partial file already closed", self.path)
            if self.guard is not None:
                self.guard()
            os.ftruncate(self.fd, size)
            os.lseek(self.fd, size, os.SEEK_SET)
            self.size = size
            self.mark = size  # start of the bytes not covered by a checkpoint yet
            self.crc = 0
            self.cache.reset(size)

    def write(self, data) -> None:
        with self._mu:
            if self.fd is None:
                raise OSError(errno.EBADF, "partial file already closed", self.path)
            if self.guard is not None:
                self.guard()
            try:
                test_fail("partial_write")
                write_all(self.fd, data)
            except OSError as e:
                raise OSError(e.errno, e.strerror, self.path) from e
            self.size += len(data)
            self.crc = zlib.crc32(data, self.crc)
            # a chunk of a large run writes GB between two checkpoints: keep its dirty pages bounded
            self.cache.advance(self.size)
        test_hook("partial_write")

    def sync(self) -> None:
        with self._mu:
            os.fsync(self.fd)
            drop_page_cache(self.fd)
            self.cache.reset(self.size)

    def checkpoint(self):
        """(start, end, crc32) of the bytes appended since the last checkpoint; a new range
        starts here."""
        with self._mu:
            r = (self.mark, self.size, self.crc)
            self.mark, self.crc = self.size, 0
            return r

    def close(self) -> bool:
        """Close the file once no write is in progress; False if a write is stuck (the
        descriptor is then left open rather than closed under the writing thread)."""
        if not self._mu.acquire(timeout=self.CLOSE_WAIT):
            log.warning("a write to %s does not finish; leaving it open", self.path)
            return False
        try:
            if self.fd is not None:
                os.close(self.fd)
                self.fd = None
            return True
        finally:
            self._mu.release()


class FastqCounter:
    """Counts records and bases of a FASTQ byte stream, block by block (C-speed slicing)."""

    def __init__(self):
        self.carry = b""
        self.phase = 0
        self.lines = 0
        self.bases = 0
        self.bad = 0

    def feed(self, data: bytes) -> None:
        buf = self.carry + data if self.carry else data
        lines = buf.split(b"\n")
        self.carry = lines.pop()
        n = len(lines)
        if not n:
            return
        self.bases += sum(map(len, lines[(1 - self.phase) % 4::4]))
        hdrs = lines[(0 - self.phase) % 4::4]
        if hdrs and sum(1 for h in hdrs if h[:1] == b"@") != len(hdrs):
            self.bad += 1
        plus = lines[(2 - self.phase) % 4::4]
        if plus and sum(1 for h in plus if h[:1] == b"+") != len(plus):
            self.bad += 1
        self.phase = (self.phase + n) % 4
        self.lines += n

    @property
    def records(self) -> int:
        return self.lines // 4

    def check(self, what: str) -> None:
        if self.carry or self.phase or self.bad:
            raise SrastreamError("%s: malformed FASTQ stream from the engine (lines=%d, trailing=%d bytes, "
                                 "bad blocks=%d)" % (what, self.lines, len(self.carry), self.bad))


class BgzfInspector:
    """Follows the BGZF block framing of one slot's output of a chunk as it streams by,
    without inflating it: every block must be a complete gzip member with a BGZF ``BC``
    extra field; the ISIZE trailers add up to the uncompressed size; the offsets of the
    first and last blocks are kept so that the first and last record can be read back
    from the partial file and inflated (``first_and_last_records``). Costs a memcpy and a
    few struct unpacks per 64 KiB block."""

    TAIL_BLOCKS = 64  # non-empty blocks kept for the last record (~4 MiB uncompressed)
    HEAD_BLOCKS = 64

    def __init__(self):
        self.buf = bytearray()
        self.off = 0          # stream offset of buf[0]
        self.usize = 0        # sum of ISIZE
        self.blocks = 0
        self.head = []        # (offset, total) of the first non-empty blocks
        self.tail = collections.deque(maxlen=self.TAIL_BLOCKS)
        self.last_isize = None
        self.error = None

    def feed(self, data) -> None:
        if self.error is not None:
            return
        buf = self.buf
        buf += data
        pos, n = 0, len(buf)
        while n - pos >= 18:
            if buf[pos] != 0x1F or buf[pos + 1] != 0x8B or buf[pos + 2] != 8 or not buf[pos + 3] & 4:
                self.error = "no BGZF block header at byte %d" % (self.off + pos)
                return
            (xlen,) = struct.unpack_from("<H", buf, pos + 10)
            if n - pos < 12 + xlen:
                break
            bsize, x, xend = None, pos + 12, pos + 12 + xlen
            while x + 4 <= xend:
                slen = struct.unpack_from("<H", buf, x + 2)[0]
                if buf[x] == 66 and buf[x + 1] == 67 and slen == 2:  # 'BC'
                    bsize = struct.unpack_from("<H", buf, x + 4)[0]
                x += 4 + slen
            if bsize is None:
                self.error = "gzip member without a BGZF BC field at byte %d" % (self.off + pos)
                return
            total = bsize + 1
            if n - pos < total:
                break
            (isize,) = struct.unpack_from("<I", buf, pos + total - 4)
            self.usize += isize
            self.blocks += 1
            self.last_isize = isize
            if isize:
                if len(self.head) < self.HEAD_BLOCKS:
                    self.head.append((self.off + pos, total))
                self.tail.append((self.off + pos, total))
            pos += total
        if pos:
            del buf[:pos]
            self.off += pos

    def check_complete(self) -> str:
        """None if the stream ended on a block boundary with an empty (EOF) block, else why not."""
        if self.error is not None:
            return self.error
        if self.buf:
            return "%d trailing bytes after the last complete BGZF block (truncated?)" % len(self.buf)
        if self.last_isize != 0:
            return "no BGZF end-of-file block at the end (truncated?)"
        return None

    def first_and_last_records(self, fd: int, base: int):
        """Read the first and last blocks back from the partial file (stream offset 0 is at
        ``base``), inflate them, and return the first and the last FASTQ record as lists of
        4 lines (None if there is no complete record)."""
        def inflate(blocks):
            out = []
            for off, total in blocks:
                out.append(zlib.decompress(os.pread(fd, total, base + off), 31))
            return b"".join(out)
        first = last = None
        if self.head:
            data = b""
            for i in range(1, len(self.head) + 1):
                data = inflate(self.head[:i])
                if data.count(b"\n") >= 4:
                    break
            lines = data.split(b"\n", 4)
            if len(lines) == 5:
                first = lines[:4]
        if self.tail:
            data = inflate(list(self.tail))
            lines = data.split(b"\n")
            if data.endswith(b"\n") and len(lines) >= 5:
                last = lines[-5:-1]
                if not (last[0].startswith(b"@") and last[2].startswith(b"+")):
                    last = None
        return first, last


def _digits_sum(first: int, last: int) -> int:
    """Sum of len(str(i)) for i in [first, last]."""
    total, d, lo = 0, 1, 1
    while lo <= last:
        hi = lo * 10 - 1
        a, b = max(first, lo), min(last, hi)
        if a <= b:
            total += (b - a + 1) * d
        d += 1
        lo *= 10
    return total


class FifoReader(threading.Thread):
    """Reads a FIFO to EOF and hands the data to ``sink``. The read end is opened
    non-blocking up front, so the engine's open never blocks and a FIFO the engine
    never opens does not hang us: once the engine has exited, no pending data and no
    hang-up means it never connected."""

    def __init__(self, path, sink, name):
        super().__init__(name=name, daemon=True)
        self.path = str(path)
        os.mkfifo(self.path, 0o600)
        self.fd = os.open(self.path, os.O_RDONLY | os.O_NONBLOCK)
        # 1 MiB instead of 64 KiB: the relay wakes up, reads and writes in bigger pieces
        enlarge_pipe(self.fd)
        self.sink = sink
        self.engine_done = threading.Event()
        self.nbytes = 0
        self.error = None
        self.tail = b""
        self.cpu = 0.0  # CPU seconds of this thread

    def discard(self) -> None:
        """Close the FIFO of a reader that was never started (setup failed)."""
        if self.ident is None and self.fd is not None:
            os.close(self.fd)
            self.fd = None

    def run(self):
        set_thread_name(self.name)
        try:
            self._relay()
        finally:
            self.cpu = time.thread_time()

    def _relay(self):
        poller = select.poll()
        poller.register(self.fd, select.POLLIN | select.POLLHUP | select.POLLERR)
        try:
            while True:
                ev = poller.poll(200)
                if not ev:
                    if self.engine_done.is_set():
                        break
                    continue
                try:
                    data = os.read(self.fd, 1 << 20)
                except BlockingIOError:
                    continue
                if not data:
                    break
                self.nbytes += len(data)
                self.tail = data[-len(BGZF_EOF):] if len(data) >= len(BGZF_EOF) else \
                    (self.tail + data)[-len(BGZF_EOF):]
                self.sink(data)
        except BaseException as e:  # noqa: BLE001 - reported by the main thread
            self.error = e
        finally:
            os.close(self.fd)
            self.fd = None


class PipeDrain(threading.Thread):
    """Copies a child's stdout pipe (blocking) into a sink. If the sink fails (e.g. the
    file system is full), the pipe is closed, so that the child gets SIGPIPE instead of
    blocking on a pipe nobody reads."""

    def __init__(self, fileobj, sink, name):
        super().__init__(name=name, daemon=True)
        self.f = fileobj
        self.sink = sink
        self.error = None
        self.nbytes = 0

    def run(self):
        set_thread_name(self.name)
        try:
            fd = self.f.fileno()
            while True:
                data = os.read(fd, 1 << 20)
                if not data:
                    break
                self.nbytes += len(data)
                self.sink(data)
        except BaseException as e:  # noqa: BLE001
            self.error = e
            try:
                self.f.close()
            except OSError:
                pass


class Context:
    """What an engine needs to convert one chunk."""

    def __init__(self, sra: Path, accession: str, env: dict, staging: Path, writers: dict,
                 threads: int, level: int, full_plus: bool, run_id=None):
        self.sra = sra
        self.accession = accession
        self.env = env
        self.staging = staging
        self.writers = writers          # slot -> PartialWriter (requested slots)
        self.threads = threads
        self.level = level
        self.full_plus = full_plus      # '+' line repeats the defline (fasterq-dump) or is bare
        self.pigz = shutil.which("pigz")
        self.relay_cpu = 0.0            # CPU seconds of the relay threads (copying, inspecting, counting)
        self.run_id = run_id or str(os.getpid())  # names the chunk's directory (pids repeat across namespaces)

    @property
    def slots(self):
        return sorted(self.writers)

    def rundir(self) -> Path:
        d = self.staging / ("run.%s" % self.run_id)
        if d.exists():
            shutil.rmtree(d)
        d.mkdir()
        return d


# --------------------------------------------------------------------------- planning

def fgsra_plan(layout, slots):
    """How fg-sra must be called for a chunk with this layout, or (None, reason)."""
    if len(layout.signatures) != 1:
        return None, "%d different read layouts in the chunk (zero-length reads or changing read types)" % len(
            layout.signatures)
    (sig,) = layout.signatures
    bio = [i for i, (t, _) in enumerate(sig, 1) if t == "B"]
    tech = [i for i, (t, _) in enumerate(sig, 1) if t == "T"]
    if any(not sig[i - 1][1] for i in bio):
        return None, "zero-length biological reads (fg-sra would route the spot as unpaired or drop it)"
    if len(bio) not in (1, 2):
        return None, "%d biological reads per spot (fg-sra writes pairs or single reads only)" % len(bio)
    use_tech = any(s in tech for s in slots)
    if use_tech and any(not sig[i - 1][1] for i in tech):
        return None, "zero-length technical reads in a requested technical slot"
    return {"bio": bio, "tech": tech if use_tech else [], "nslots": len(sig)}, None


# --------------------------------------------------------------------------- runner

def _describe(e) -> str:
    return describe_oserror(e) if isinstance(e, OSError) else str(e) or type(e).__name__


def _wait_engine(proc, readers, what, watch=None, oom0=None):
    """Wait for the engine to exit; raise as soon as a relay or ``watch()`` (the
    compressors) reports a problem (the caller then kills everything)."""
    while True:
        try:
            proc.wait(0.25)
            break
        except subprocess.TimeoutExpired:
            pass
        # the compressors first: a relay fails with EPIPE because its compressor stopped on an error
        problem = watch() if watch is not None else None
        if problem:
            raise SrastreamError("%s: %s%s" % (what, problem, oom_note(oom0)))
        for r in readers:
            if r.error is not None:
                raise SrastreamError("%s: output relay failed: %s" % (what, _describe(r.error)))
    for r in readers:
        r.engine_done.set()


def _join_relays(relays, watch=None, kill=None, limit=None) -> "str | None":
    """Wait for the relay threads to finish. If ``watch()`` reports a problem meanwhile
    (a compressor died, its output could not be written), ``kill()`` is called, which
    makes a relay blocked on that compressor fail, and the problem is returned. Never
    waits longer than ``limit`` seconds after a problem (relays are daemon threads, and
    the caller fails anyway)."""
    problem = None
    deadline = time.time() + limit if limit is not None else None
    for r in relays:
        r.engine_done.set()
    while True:
        alive = [r for r in relays if r.is_alive()]
        if not alive:
            return problem
        alive[0].join(0.25)
        if problem is None and watch is not None:
            problem = watch()
            if problem:
                if kill is not None:
                    kill()
                deadline = time.time() + 10 if deadline is None else min(deadline, time.time() + 10)
        if deadline is not None and time.time() > deadline:
            log.warning("output relay(s) %s did not stop", ", ".join(r.name for r in alive))
            return problem or "output relay(s) did not stop"


def _engine_log_tail(path: Path, n=2000) -> str:
    try:
        return path.read_bytes()[-n:].decode(errors="replace").strip()
    except OSError:
        return ""


def run_fgsra(ctx: Context, first: int, last: int, get_layout, plan, slots) -> dict:
    """``get_layout()`` returns the full layout scan of the chunk; it may still be running
    while fg-sra converts (the plan may come from the chunk's first spots), and is
    checked to imply the same plan before the chunk is accepted."""
    rd = ctx.rundir()
    what = "fg-sra spots %d-%d" % (first, last)
    oom0 = oom_kills()
    readers = {}
    paths = {}
    inspect = {}
    base = {s: ctx.writers[s].size for s in ctx.slots}
    discards = []
    try:
        for s in ctx.slots:
            if s <= plan["nslots"]:
                p = rd / ("slot%d.fq.gz" % s)
                inspect[s] = BgzfInspector()

                def sink(data, w=ctx.writers[s], b=inspect[s]):
                    w.write(data)
                    b.feed(data)
                readers[s] = FifoReader(p, sink, "relay-slot%d" % s)
                paths[s] = str(p)

        def out(s):
            """Requested slot: its FIFO. Unrequested: /dev/null, but fg-sra refuses the same file
            for two outputs, so further unrequested outputs get a plain-text FIFO we discard."""
            if s in paths:
                return paths[s]
            if not discards:
                discards.append(None)
                return os.devnull
            p = rd / ("discard%d.fq" % len(discards))
            discards.append(FifoReader(p, lambda data: None, "relay-discard%d" % len(discards)))
            return str(p)
        metrics = rd / "metrics.tsv"
        cmd = ["fg-sra", "fastq", "--offline", "--min-spot-id", first, "--max-spot-id", last,
               "--accession", ctx.accession, "--defline", FGSRA_DEFLINE, "--compression-level", ctx.level,
               "--threads", ctx.threads, "--metrics", metrics]
        if len(plan["bio"]) == 2:
            cmd += ["-1", out(plan["bio"][0]), "-2", out(plan["bio"][1])]
        else:
            cmd += ["-u", out(plan["bio"][0])]
        for t in plan["tech"]:
            cmd += ["--technical", out(t)]
        cmd.append(ctx.sra)
        elog = rd / "engine.log"
    except BaseException:
        for r in list(readers.values()) + [d for d in discards if d is not None]:
            r.discard()
        raise
    relays = list(readers.values()) + [d for d in discards if d is not None]
    for r in relays:
        r.start()
    proc = None
    ok = False
    try:
        with open(elog, "wb") as lf:
            proc = popen(cmd, stdin=subprocess.DEVNULL, stdout=lf, stderr=lf, env=ctx.env)
        test_hook("engine_started")
        _wait_engine(proc, relays, what)
        # the engine is done: the relays copy what is left in the FIFOs
        problem = _join_relays(relays, limit=RELAY_DRAIN_LIMIT)
        if problem:
            raise SrastreamError("%s: %s after the engine exited" % (what, problem))
        ok = True
    finally:
        if not ok:
            if proc is not None and proc.poll() is None:  # interrupted (signal, relay error): stop the engine first
                terminate([proc], grace=2)
            _join_relays(relays, limit=30)
        for r in relays:
            ctx.relay_cpu += r.cpu
    for s, r in readers.items():
        if r.error is not None:
            raise SrastreamError("%s: relay for slot %d failed: %s" % (what, s, _describe(r.error)))
    if proc.returncode != 0:
        raise SrastreamError("%s %s%s:\n%s" % (what, describe_exit(proc.returncode), oom_note(oom0),
                                               _engine_log_tail(elog)))
    for line in _engine_log_tail(elog, 600).splitlines():
        log.debug("fg-sra: %s", line)
    m = _read_metrics(metrics)
    nspots = last - first + 1
    layout = get_layout()
    full_plan, reason = fgsra_plan(layout, slots)
    if full_plan != plan:
        raise ChunkMismatch("%s: the chunk's full layout scan does not allow the fg-sra plan made from its first "
                            "spots (%s)" % (what, reason or "different plan"))

    def need(key, want):
        got = int(m.get(key, "-1") or -1)
        if got != want:
            raise ChunkMismatch("%s: fg-sra metrics %s=%d, expected %d" % (what, key, got, want))

    need("spots_converted", nspots)
    for key in ("spots_no_bio_reads", "spots_too_many_bio_reads", "spots_filtered", "spots_technical_mismatch",
                "pairs_unrouted", "unpaired_unrouted"):
        need(key, 0)
    if len(plan["bio"]) == 2:
        need("pairs_written", nspots)
    else:
        need("unpaired_written", nspots)
    bio_bases = sum(int(m.get("biological_%s_bases" % f, 0) or 0) for f in ("pass", "reject", "criteria", "redacted"))
    exp_bio = sum(layout.slot_bases(s) for s in plan["bio"])
    if bio_bases != exp_bio:
        raise ChunkMismatch("%s: fg-sra wrote %d biological bases, layout scan says %d" % (what, bio_bases, exp_bio))
    if plan["tech"]:
        need("technical_reads_written", nspots * len(plan["tech"]))
        tech_bases = sum(int(m.get("technical_%s_bases" % f, 0) or 0)
                         for f in ("pass", "reject", "criteria", "redacted"))
        exp_tech = sum(layout.slot_bases(s) for s in plan["tech"])
        if tech_bases != exp_tech:
            raise ChunkMismatch("%s: fg-sra wrote %d technical bases, expected %d" % (what, tech_bases, exp_tech))
    res = {}
    for s in ctx.slots:
        r = readers.get(s)
        if r is None:
            if layout.slot_records(s):
                raise ChunkMismatch("%s: slot %d not written" % (what, s))
            res[s] = {"records": 0, "bases": 0, "bytes": 0}
            continue
        if r.tail != BGZF_EOF:
            raise ChunkMismatch("%s: slot %d output does not end with a BGZF EOF block (truncated?)" % (what, s))
        problem = inspect[s].check_complete()
        if problem:
            raise ChunkMismatch("%s: slot %d output: %s" % (what, s, problem))
        res[s] = {"records": layout.slot_records(s), "bases": layout.slot_bases(s), "bytes": r.nbytes,
                  "usize": inspect[s].usize}
    _check_slot_outputs(ctx, what, first, last, layout, m, inspect, base)
    shutil.rmtree(rd, ignore_errors=True)
    return res


def _check_slot_outputs(ctx, what, first, last, layout, metrics, inspect, base):
    """Per-slot checks of an fg-sra chunk's output (fg-sra's own metrics count per kind of
    output, not per slot, so they do not catch outputs that are swapped or misrouted):

    * size: a record of slot s for spot i is ``@<acc>.<i> <name> length=<L>`` + sequence +
      ``+`` + quality = len(acc) + digits(i) + len(name) + digits(L) + 2L + 16 bytes, so the
      uncompressed size of the slot's output (sum of the BGZF ISIZE trailers) minus what the
      layout scan predicts from its records, bases and read lengths leaves the total length
      of the names. Without original names (fg-sra's metrics) that must be exactly the sum
      of the digits of the spot ids; with names, the same for every requested slot.
    * the first and the last record of every slot equal the archive's for the chunk's first
      and last spot (name, length, sequence and quality from ``vdb-dump``).
    """
    acc = ctx.accession
    nspots = last - first + 1
    sd = _digits_sum(first, last)
    names_known = str(metrics.get("original_names", "")).lower() == "false"
    rest = {}
    for s, b in inspect.items():
        if layout.slot_records(s) != nspots:
            raise ChunkMismatch("%s: slot %d has %d non-empty reads for %d spots" % (
                what, s, layout.slot_records(s), nspots))
        predicted = nspots * (len(acc) + 16) + sd + layout.slot_lendigits(s) + 2 * layout.slot_bases(s)
        rest[s] = b.usize - predicted
        if names_known and rest[s] != sd:
            raise ChunkMismatch("%s: slot %d output has %d uncompressed bytes, %d expected from the layout scan "
                                "(records, bases and read lengths of the slot)" % (what, s, b.usize, predicted + sd))
        if rest[s] < nspots:
            raise ChunkMismatch("%s: slot %d output has %d uncompressed bytes, too few for %d records with %d bases" % (
                what, s, b.usize, nspots, layout.slot_bases(s)))
    if len(set(rest.values())) > 1:
        raise ChunkMismatch("%s: the slots' output sizes do not fit the layout scan with the same read names "
                            "(name bytes per slot: %s)" % (what, ", ".join("%d: %d" % kv for kv in sorted(rest.items()))))
    anchors = layout.anchors
    if anchors is None:
        raise ChunkMismatch("%s: no reference records of the chunk's first and last spot" % what)
    for s, b in inspect.items():
        rfd = os.open(ctx.writers[s].path, os.O_RDONLY)
        try:
            first_rec, last_rec = b.first_and_last_records(rfd, base[s])
        finally:
            os.close(rfd)
        for spot, rec, which in ((first, first_rec, "first"), (last, last_rec, "last")):
            a = anchors.get(spot)
            if a is None or s > len(a["reads"]):
                raise ChunkMismatch("%s: no reference record for spot %d slot %d" % (what, spot, s))
            seq, qual = a["reads"][s - 1]
            if rec is None:
                raise ChunkMismatch("%s: slot %d: cannot read back its %s record" % (what, s, which))
            hdr = rec[0].decode(errors="replace")
            pre, suf = "@%s.%d " % (acc, spot), " length=%d" % len(seq)
            name = hdr[len(pre):len(hdr) - len(suf)] if hdr.startswith(pre) and hdr.endswith(suf) else None
            want_name = a["name"] if a["name"] is not None else (str(spot) if names_known else name)
            if name is None or name != want_name or rec[1].decode(errors="replace") != seq \
                    or rec[2] != b"+" or rec[3].decode(errors="replace") != qual:
                raise ChunkMismatch("%s: slot %d: the %s record differs from the archive's spot %d read %d:\n  %r\n"
                                    "  expected @%s.%d %s length=%d / %s..." % (
                                        what, s, which, spot, s, b"\n".join(rec)[:300], acc, spot, want_name,
                                        len(seq), seq[:40]))


def _read_metrics(path: Path) -> dict:
    try:
        lines = path.read_text().splitlines()
    except OSError as e:
        raise ChunkMismatch("fg-sra metrics file missing: %s" % e)
    lines = [ln for ln in lines if ln.strip()]
    if len(lines) < 2:
        raise ChunkMismatch("fg-sra metrics file %s is empty" % path)
    return dict(zip(lines[0].split("\t"), lines[1].split("\t")))


class _Gzipper:
    """Compressor for one slot: pigz child (stdout drained into the partial) or zlib."""

    def __init__(self, ctx: Context, slot: int, threads: int):
        self.writer = ctx.writers[slot]
        self.slot = slot
        self.proc = None
        self.drain = None
        self.closing = False
        if ctx.pigz:
            self.proc = popen([ctx.pigz, "-%d" % ctx.level, "-n", "-p", str(max(1, threads)), "-c"],
                              stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=subprocess.PIPE, env=ctx.env)
            self.drain = PipeDrain(self.proc.stdout, self.writer.write, "pigz-slot%d" % slot)
            self.drain.start()
            self.err = StderrTail(self.proc.stderr)
        else:
            self.z = zlib.compressobj(ctx.level, zlib.DEFLATED, 31)

    def problem(self) -> "str | None":
        """Why this compressor cannot go on (its output could not be written, or pigz
        exited before its input ended), else None."""
        if not self.proc:
            return None
        if self.drain.error is not None:
            return "writing the compressed output of slot %d failed: %s" % (self.slot, _describe(self.drain.error))
        if not self.closing and self.proc.poll() is not None:
            return "pigz for slot %d exited early: it %s" % (self.slot, describe_exit(self.proc.returncode))
        return None

    def write(self, data) -> None:
        if self.proc:
            write_all(self.proc.stdin.fileno(), data)
        else:
            out = self.z.compress(data)
            if out:
                self.writer.write(out)

    def close(self) -> None:
        if self.proc:
            self.closing = True
            self.proc.stdin.close()
            self.drain.join()
            rc = self.proc.wait()
            err = self.err.text()
            self.proc.stdout.close()
            if rc != 0 or self.drain.error:
                raise SrastreamError("pigz for slot %d %s: %s %s" % (
                    self.slot, describe_exit(rc), err.strip()[-500:],
                    _describe(self.drain.error) if self.drain.error else ""))
        else:
            self.writer.write(self.z.flush())

    def kill(self) -> None:
        if self.proc:
            terminate([self.proc], grace=1)


def run_fastqdump(ctx: Context, first: int, last: int, layout) -> dict:
    rd = ctx.rundir()
    what = "fastq-dump spots %d-%d" % (first, last)
    oom0 = oom_kills()
    sra = ctx.sra
    if not sra.name.endswith((".sra", ".sralite")):
        link = rd / (ctx.accession + ".sra")
        link.symlink_to(sra)
        sra = link
    stem = sra.name.rsplit(".", 1)[0]
    nslots = max([layout.nslots] + ctx.slots)
    per = max(1, ctx.threads // max(1, len(ctx.slots)))
    gz, counters, readers = {}, {}, {}
    proc = None
    ok = False

    def watch():
        for g in gz.values():
            problem = g.problem()
            if problem:
                return problem
        return None

    def kill_all():
        terminate([proc] + [g.proc for g in gz.values() if g.proc], grace=1)

    try:
        for s in range(1, nslots + 1):
            p = rd / ("%s_%d.fastq" % (stem, s))
            if s in ctx.writers:
                gz[s] = _Gzipper(ctx, s, per)
                counters[s] = FastqCounter()

                def sink(data, c=counters[s], g=gz[s]):
                    c.feed(data)
                    g.write(data)
                readers[s] = FifoReader(p, sink, "relay-slot%d" % s)
            else:
                p.symlink_to(os.devnull)
        name = "@%s.$si $sn length=$rl" % ctx.accession
        plus = ("+" + name[1:]) if ctx.full_plus else "+"
        cmd = ["fastq-dump", "-N", first, "-X", last, "--split-files", "-O", rd,
               "--defline-seq", name, "--defline-qual", plus, sra]
        elog = rd / "engine.log"
        for r in readers.values():
            r.start()
        with open(elog, "wb") as lf:
            proc = popen(cmd, stdin=subprocess.DEVNULL, stdout=lf, stderr=lf, env=ctx.env)
        test_hook("engine_started")
        # a failed write of the compressed output (full file system ...) stops pigz, then the relay
        # feeding it, then fastq-dump: watch the compressors, not only the engine
        _wait_engine(proc, list(readers.values()), what, watch, oom0)
        problem = _join_relays(list(readers.values()), watch, kill_all, limit=RELAY_DRAIN_LIMIT) or watch()
        if problem:
            raise SrastreamError("%s: %s%s" % (what, problem, oom_note(oom0)))
        for s, r in readers.items():
            if r.error is not None:
                raise SrastreamError("%s: relay for slot %d failed: %s" % (what, s, _describe(r.error)))
        if proc.returncode != 0:
            raise SrastreamError("%s %s%s:\n%s" % (what, describe_exit(proc.returncode), oom_note(oom0),
                                                   _engine_log_tail(elog)))
        for g in gz.values():
            g.close()
        stray = [q.name for q in rd.iterdir() if q.is_file() and not q.is_symlink()
                 and q.name.endswith(".fastq")]
        if stray:
            raise SrastreamError("%s: unexpected output files %s (read slots beyond the layout scan?)" % (
                what, ", ".join(stray)))
        ok = True
    finally:
        if not ok:
            # engine and compressors first: a relay blocked writing to a compressor then fails at once
            kill_all()
            for r in readers.values():
                r.discard()  # never started (setup failed): close its FIFO
            _join_relays([r for r in readers.values() if r.ident is not None], limit=10)
            for g in gz.values():
                if g.drain is not None:
                    g.drain.join(10)
        for r in readers.values():
            ctx.relay_cpu += r.cpu
    res = {}
    for s in ctx.slots:
        c = counters[s]
        c.check("%s slot %d" % (what, s))
        if c.records != layout.slot_records(s) or c.bases != layout.slot_bases(s):
            raise ChunkMismatch("%s: slot %d has %d records / %d bases, layout scan says %d / %d" % (
                what, s, c.records, c.bases, layout.slot_records(s), layout.slot_bases(s)))
        res[s] = {"records": c.records, "bases": c.bases, "bytes": readers[s].nbytes}
    shutil.rmtree(rd, ignore_errors=True)
    return res
