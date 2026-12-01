"""Local SRA archives: locating the file, fingerprinting, metadata and read layout.

Everything here reads local files only. sra-tools are run with a private settings file
(``NCBI_SETTINGS``) that disables remote repositories and cloud detection, so that they do not
touch the network (they otherwise probe the cloud metadata service even for local paths).
"""

from __future__ import annotations

import collections
import hashlib
import os
import re
import subprocess
import threading
import uuid
from pathlib import Path

from .util import (SrastreamError, StderrTail, enlarge_pipe, log, name_path, popen, run_capture, set_thread_name,
                   terminate, test_hook)

SRA_SUFFIXES = (".sra", ".sralite")
SETTINGS_NAME = "srastream-offline.mkfg"

OFFLINE_SETTINGS = """\
/repository/remote/disabled = "true"
/libs/cloud/provider = "none"
/libs/cloud/report_instance_identity = "false"
/libs/cloud/accept_aws_charges = "false"
/libs/cloud/accept_gcp_charges = "false"
"""


def locate_sra(path) -> Path:
    """A local .sra/.sralite file, or a prefetch output directory holding exactly one;
    the absolute path *as named* (a symlink is not resolved: its name gives the
    accession, as for fasterq-dump)."""
    p = Path(path).absolute()
    if p.is_dir():
        found = sorted(q for q in p.iterdir() if q.is_file() and q.name.endswith(SRA_SUFFIXES))
        if len(found) != 1:
            raise SrastreamError("%s: expected exactly one *.sra or *.sralite file in the directory, found %d%s" % (
                p, len(found), (": " + ", ".join(q.name for q in found)) if found else ""))
        p = found[0]
    elif not p.is_file():
        raise SrastreamError("%s: no such file or directory (srastream reads local archives only; download it "
                             "first with 'srastream fetch' or prefetch)" % p)
    return p


def resolve_sra(path) -> Path:
    """``locate_sra`` with symlinks resolved: the path to read the archive from."""
    return locate_sra(path).resolve()


def accession_of(path: Path) -> str:
    name = path.name
    for suf in SRA_SUFFIXES:
        if name.endswith(suf):
            return name[: -len(suf)]
    return name


def fingerprint(path: Path, sample: int = 1 << 20) -> dict:
    """Size plus a hash of the first, middle and last MiB: cheap, and robust to the file
    being copied or re-downloaded (mtime is recorded but not compared)."""
    st = path.stat()
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for off in sorted({0, max(0, st.st_size // 2 - sample // 2), max(0, st.st_size - sample)}):
            f.seek(off)
            h.update(f.read(sample))
    return {"size": st.st_size, "sample_sha256": h.hexdigest(), "mtime_ns": st.st_mtime_ns}


def offline_env(settings_dir) -> dict:
    """Environment for sra-tools children: remote access and cloud probing disabled.

    The settings file is written once per run, before any tool starts (atomically, with a
    temporary file of its own). It includes a ``/LIBS/GUID``: without one, every tool
    rewrites the file to add one, and tools started in parallel would rewrite it
    concurrently."""
    settings = Path(settings_dir) / SETTINGS_NAME
    text = '/LIBS/GUID = "%s"\n' % uuid.uuid4() + OFFLINE_SETTINGS
    tmp = "%s.%d.%s.tmp" % (settings, os.getpid(), os.urandom(4).hex())
    try:
        with open(tmp, "w") as f:
            f.write(text)
    except OSError as e:
        try:
            os.unlink(tmp)
        except OSError:
            pass
        raise name_path(e, tmp)
    os.replace(tmp, str(settings))
    env = dict(os.environ)
    env["NCBI_SETTINGS"] = str(settings)
    return env


def id_range(path: Path, env) -> tuple:
    """(first spot id, spot count) of the archive's SEQUENCE table."""
    try:
        out = run_capture(["vdb-dump", "--id_range", str(path)], env=env)
    except SrastreamError as e:
        raise SrastreamError("%s: cannot read it as an SRA archive (not an .sra/.sralite file, or damaged?): %s" % (
            path, e))
    m = re.search(r"first-row\s*=\s*([\d,]+),\s*row-count\s*=\s*([\d,]+)", out)
    if not m:
        raise SrastreamError("cannot parse 'vdb-dump --id_range' output: %r" % out.strip()[:300])
    return int(m.group(1).replace(",", "")), int(m.group(2).replace(",", ""))


def stored_totals(path: Path, env) -> dict:
    """Spot and base counts stored in the archive's metadata (``sra-stat --quick``);
    empty dict if not available."""
    try:
        out = run_capture(["sra-stat", "--quick", "--xml", str(path)], env=env)
    except SrastreamError as e:
        log.warning("sra-stat failed, stored totals not checked: %s", e)
        return {}
    m = re.search(r"<Run\b([^>]*)>", out)
    res = {}
    if m:
        for key in ("spot_count", "base_count", "base_count_bio"):
            mm = re.search(r'\b%s="(\d+)"' % key, m.group(1))
            if mm:
                res[key] = int(mm.group(1))
    return res


class Layout:
    """Read-layout statistics of a spot range, from the READ_LEN and READ_TYPE columns.

    Slots are numbered from 1 like fasterq-dump's ``<acc>_<slot>.fastq`` files: the
    position of the read within the spot, technical reads included.
    """

    def __init__(self):
        self.spots = 0
        self.nonempty = {}   # slot -> reads with length > 0
        self.empty = {}      # slot -> zero-length reads
        self.bases = {}      # slot -> bases
        self.minlen = {}
        self.maxlen = {}
        self.types = {}      # slot -> {"B": n, "T": n} (non-empty reads)
        self.lendigits = {}  # slot -> sum over non-empty reads of len(str(length)) ("length=<len>" in deflines)
        self.anchors = None  # {spot id: anchor record} of the first and last spot (read_anchors), if fetched
        self.signatures = collections.Counter()  # (("B"|"T", nonempty bool), ...) -> spots

    # -- building
    def add_line(self, line: bytes, count: int) -> None:
        lens_s, _, types_s = line.rstrip(b"\n").partition(b"\t")
        lens = [int(x) for x in lens_s.split(b",") if x.strip()]
        # numeric READ_TYPE (vdb-dump -n): bit 0 set = biological, clear = technical;
        # bits 1/2 are forward/reverse orientation
        types = [(int(t) & 1) == 0 for t in types_s.split(b",") if t.strip()] if lens else []
        if len(types) != len(lens):
            raise SrastreamError("unexpected vdb-dump layout line: %r" % line[:200])
        self.spots += count
        sig = []
        for i, (ln, tech) in enumerate(zip(lens, types), 1):
            t = "T" if tech else "B"
            sig.append((t, ln > 0))
            if ln > 0:
                self.nonempty[i] = self.nonempty.get(i, 0) + count
                self.bases[i] = self.bases.get(i, 0) + ln * count
                self.lendigits[i] = self.lendigits.get(i, 0) + len(str(ln)) * count
                self.minlen[i] = min(self.minlen.get(i, ln), ln)
                self.maxlen[i] = max(self.maxlen.get(i, ln), ln)
                d = self.types.setdefault(i, {})
                d[t] = d.get(t, 0) + count
            else:
                self.empty[i] = self.empty.get(i, 0) + count
        self.signatures[tuple(sig)] += count

    def merge(self, other: "Layout") -> None:
        """Add the counts of another range's layout (anchors are not merged)."""
        self.spots += other.spots
        for mine, theirs in ((self.nonempty, other.nonempty), (self.empty, other.empty), (self.bases, other.bases),
                             (self.lendigits, other.lendigits)):
            for k, v in theirs.items():
                mine[k] = mine.get(k, 0) + v
        for k, v in other.minlen.items():
            self.minlen[k] = min(self.minlen.get(k, v), v)
        for k, v in other.maxlen.items():
            self.maxlen[k] = max(self.maxlen.get(k, v), v)
        for k, d in other.types.items():
            mine = self.types.setdefault(k, {})
            for t, n in d.items():
                mine[t] = mine.get(t, 0) + n
        self.signatures.update(other.signatures)

    @property
    def nslots(self) -> int:
        return max([len(s) for s in self.signatures] or [0])

    def slot_records(self, slot) -> int:
        return self.nonempty.get(slot, 0)

    def slot_bases(self, slot) -> int:
        return self.bases.get(slot, 0)

    def slot_lendigits(self, slot) -> int:
        return self.lendigits.get(slot, 0)

    def total_bases(self) -> int:
        return sum(self.bases.values())

    # -- serialisation (kept in the checkpoint as running totals)
    def to_json(self) -> dict:
        return {"spots": self.spots,
                "slots": {str(s): {"records": self.nonempty.get(s, 0), "bases": self.bases.get(s, 0),
                                   "empty": self.empty.get(s, 0)} for s in range(1, self.nslots + 1)}}

    def describe(self) -> dict:
        slots = []
        for s in range(1, self.nslots + 1):
            n = self.nonempty.get(s, 0)
            t = self.types.get(s, {})
            slots.append({
                "slot": s,
                "type": ("technical" if set(t) == {"T"} else "biological" if set(t) == {"B"}
                         else "mixed" if t else "empty"),
                "nonempty": n, "empty": self.empty.get(s, 0), "bases": self.bases.get(s, 0),
                "min_len": self.minlen.get(s), "max_len": self.maxlen.get(s),
                "mean_len": round(self.bases.get(s, 0) / n, 2) if n else None,
                "technical_reads": t.get("T", 0), "biological_reads": t.get("B", 0)})
        return {"spots": self.spots, "slots": slots,
                "signatures": [{"reads": "".join(t if ne else t.lower() for t, ne in sig), "spots": c}
                               for sig, c in self.signatures.most_common()]}


SCAN_PART_MIN_SPOTS = 1_000_000  # parallel layout scans: at least this many spots per vdb-dump


def count_lines(fd: int, add=None) -> collections.Counter:
    """Reads ``fd`` to EOF and calls ``add(line, n)`` for the distinct lines (without the
    newline) of each block and how often they occur there; without ``add``, returns the
    counts of the whole stream. A layout scan has one line per spot and nearly always one
    distinct line, so a block that consists of one line repeated is counted with a single
    comparison; other blocks are split and counted (both at C speed). Per block, so that
    memory does not grow with the number of distinct lines (variable read lengths)."""
    if add is None:
        counts = collections.Counter()

        def add(line, n):
            counts[line] += n
        count_lines(fd, add)
        return counts
    carry = b""
    while True:
        data = os.read(fd, 1 << 20)
        if not data:
            break
        block = carry + data if carry else data
        cut = block.rfind(b"\n") + 1
        carry = block[cut:]
        if not cut:
            continue
        body = block[:cut] if cut < len(block) else block
        n = body.count(b"\n")
        first = body[:body.index(b"\n") + 1]
        if len(first) * n == len(body) and body == first * n:
            add(first[:-1], n)
        else:
            lines = body.split(b"\n")
            lines.pop()
            for line, c in collections.Counter(lines).items():
                add(line, c)
    if carry:
        add(carry, 1)
    return None


def _scan_part(path: Path, first: int, last: int, env) -> Layout:
    cmd = ["vdb-dump", "-n", "-C", "READ_LEN,READ_TYPE", "-f", "tab", "-R", "%d-%d" % (first, last), str(path)]
    p = popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, env=env)
    err = StderrTail(p.stderr)
    lay = Layout()

    def add(line, n):
        if not lay.spots:
            test_hook("scan_reading")
        lay.add_line(line, n)
    try:
        enlarge_pipe(p.stdout.fileno())
        count_lines(p.stdout.fileno(), add)
    except BaseException:
        # interrupted (signal, error): vdb-dump would not notice the closed pipe before the end of its range
        terminate([p], grace=1)
        raise
    finally:
        p.stdout.close()
        rc = p.wait()
        msg = err.text()
    if rc != 0:
        raise SrastreamError("vdb-dump (layout scan of spots %d-%d) failed with exit code %d: %s" % (
            first, last, rc, msg.strip()[-1500:]))
    return lay


def scan_layout(path: Path, first: int, last: int, env, parts: int = 1) -> Layout:
    """Layout of spots [first, last] via ``vdb-dump -C READ_LEN,READ_TYPE`` (cheap columns,
    ~0.5 us of CPU per spot, single-threaded). With ``parts`` > 1 the range is split into
    that many sub-ranges (of at least ``SCAN_PART_MIN_SPOTS``) scanned concurrently, so
    that on many cores the scan of the next chunk keeps up with the engine."""
    nspots = last - first + 1
    parts = max(1, min(int(parts), nspots // SCAN_PART_MIN_SPOTS))
    if parts == 1:
        lay = _scan_part(path, first, last, env)
    else:
        bounds = [first + nspots * i // parts for i in range(parts + 1)]
        results = [None] * parts

        def work(i):
            set_thread_name("scan-part%d" % i)
            try:
                results[i] = _scan_part(path, bounds[i], bounds[i + 1] - 1, env)
            except BaseException as e:  # noqa: BLE001 - re-raised below
                results[i] = e
        threads = [threading.Thread(target=work, args=(i,), daemon=True) for i in range(parts)]
        for t in threads:
            t.start()
        for t in threads:
            t.join()
        lay = Layout()
        for r in results:
            if isinstance(r, BaseException):
                raise r
            lay.merge(r)
    if lay.spots != nspots:
        raise SrastreamError("layout scan of spots %d-%d returned %d rows, expected %d" % (
            first, last, lay.spots, nspots))
    return lay


ANCHOR_COLUMNS = "NAME,READ_LEN,READ,(INSDC:quality:text:phred_33)QUALITY"


def read_anchors(path: Path, spots, env) -> dict:
    """The records of a few spots as fasterq-dump writes them, straight from the archive
    (``vdb-dump`` of NAME, READ_LEN, READ and QUALITY as text): {spot id: {"name": str or
    None, "reads": [(sequence, quality), ...]}} with one (possibly empty) read per slot.
    Used to check the first and last record of each slot of an fg-sra chunk. NAME is None
    if the archive has no NAME column."""
    spots = sorted(set(int(s) for s in spots))
    rng = ",".join(str(s) for s in spots)
    for cols in (ANCHOR_COLUMNS, ANCHOR_COLUMNS.split(",", 1)[1]):
        try:
            out = run_capture(["vdb-dump", "-C", cols, "-f", "tab", "-R", rng, str(path)], env=env)
            break
        except SrastreamError as e:
            last = e
    else:
        raise last
    lines = [ln for ln in out.split("\n") if ln]
    if len(lines) != len(spots):
        raise SrastreamError("vdb-dump of spots %s returned %d rows" % (rng, len(lines)))
    res = {}
    for spot, line in zip(spots, lines):
        f = line.split("\t")
        name = f.pop(0) if cols == ANCHOR_COLUMNS else None
        if len(f) != 3:
            raise SrastreamError("unexpected vdb-dump row for spot %d: %r" % (spot, line[:300]))
        lens = [int(x) for x in f[0].split(",") if x.strip()]
        seq, qual = f[1], f[2]
        if sum(lens) != len(seq) or len(seq) != len(qual):
            raise SrastreamError("vdb-dump row for spot %d: read lengths %s do not add up" % (spot, lens))
        reads, pos = [], 0
        for ln in lens:
            reads.append((seq[pos:pos + ln], qual[pos:pos + ln]))
            pos += ln
        res[spot] = {"name": name, "reads": reads}
    return res
