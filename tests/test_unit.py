import gzip
import os
import json
import random
import signal
import socket
import subprocess
import sys
import textwrap
import threading
import time
from pathlib import Path

import pytest

from srastream.archive import Layout, accession_of, resolve_sra
from srastream.dump import parse_read_specs
from srastream.engines import FastqCounter, fgsra_plan
from srastream.fetch import choose_location
from srastream import util
from srastream.util import SrastreamError, atomic_write_json, read_json

FIX = Path(__file__).parent / "fixtures"


def test_parse_read_specs():
    r = parse_read_specs(["1=a/R1.fq.gz", "3=b/R2.fq.gz"])
    assert sorted(r) == [1, 3] and r[1].is_absolute() and r[1].name == "R1.fq.gz"
    for bad in (["x=a"], ["0=a"], ["1"], ["1="], ["1=a", "1=b"], ["1=a", "2=a"], []):
        with pytest.raises(SrastreamError):
            parse_read_specs(bad)


def _fastq(recs):
    return b"".join(b"@r%d x length=%d\n%s\n+\n%s\n" % (i, len(s), s, b"F" * len(s)) for i, s in enumerate(recs))


@pytest.mark.parametrize("seed", range(5))
def test_fastq_counter_block_boundaries(seed):
    rng = random.Random(seed)
    seqs = [bytes(rng.choice(b"ACGT") for _ in range(rng.randint(1, 40))) for _ in range(300)]
    data = _fastq(seqs)
    c = FastqCounter()
    pos = 0
    while pos < len(data):
        n = rng.randint(1, 50)
        c.feed(data[pos:pos + n])
        pos += n
    c.check("t")
    assert c.records == len(seqs)
    assert c.bases == sum(map(len, seqs))


def test_fastq_counter_detects_truncation():
    c = FastqCounter()
    c.feed(_fastq([b"ACGT", b"GG"])[:-3])
    with pytest.raises(SrastreamError):
        c.check("t")


def _layout(lines):
    lay = Layout()
    for line, n in lines:
        lay.add_line(line, n)
    return lay


BB = b"1, 1"


def test_layout_and_plan_pairs():
    lay = _layout([(b"28, 150\t" + BB + b"\n", 10)])
    assert lay.spots == 10 and lay.nslots == 2
    assert lay.slot_records(2) == 10 and lay.slot_bases(2) == 1500
    plan, reason = fgsra_plan(lay, [1, 2])
    assert plan == {"bio": [1, 2], "tech": [], "nslots": 2} and reason is None


def test_plan_technical_and_fallbacks():
    t4 = b"10, 10, 28, 90\t0, 0, " + BB + b"\n"
    plan, _ = fgsra_plan(_layout([(t4, 5)]), [3, 4])
    assert plan == {"bio": [3, 4], "tech": [], "nslots": 4}
    plan, _ = fgsra_plan(_layout([(t4, 5)]), [2, 4])
    assert plan["tech"] == [1, 2]
    # orphans: two signatures
    orph = _layout([(b"28, 150\t" + BB + b"\n", 5),
                    (b"0, 150\t0, 1\n", 1)])
    assert orph.empty == {1: 1}
    assert fgsra_plan(orph, [1, 2])[0] is None
    # four biological reads
    b4 = b"10, 10, 28, 90\t" + BB + b", " + BB + b"\n"
    assert "4 biological" in fgsra_plan(_layout([(b4, 3)]), [1])[1]
    # single-read latf run: empty technical 2nd slot is fine unless requested
    single = _layout([(b"28, 0\t3, 0\n", 4)])
    assert fgsra_plan(single, [1])[0] == {"bio": [1], "tech": [], "nslots": 2}
    assert fgsra_plan(single, [1, 2])[0] is None


def test_layout_describe_signatures():
    lay = _layout([(b"28, 150\t" + BB + b"\n", 3), (b"28, 0\t3, 0\n", 1)])
    d = lay.describe()
    assert d["signatures"][0] == {"reads": "BB", "spots": 3}
    assert d["signatures"][1] == {"reads": "Bt", "spots": 1}
    assert d["slots"][1]["type"] == "biological" and d["slots"][1]["empty"] == 1


def test_resolve_sra(tmp_path):
    d = tmp_path / "SRR1"
    d.mkdir()
    with pytest.raises(SrastreamError):
        resolve_sra(d)
    (d / "SRR1.sra").write_bytes(b"x")
    (d / "SRR1.sra.md5").write_text("x")
    assert resolve_sra(d) == (d / "SRR1.sra").resolve()
    (d / "SRR1.sralite").write_bytes(b"x")
    with pytest.raises(SrastreamError):
        resolve_sra(d)
    with pytest.raises(SrastreamError):
        resolve_sra(tmp_path / "nope.sra")
    assert accession_of(Path("x/SRR9.sralite")) == "SRR9"


def test_atomic_write_json(tmp_path):
    p = tmp_path / "s.json"
    atomic_write_json(p, {"a": 1})
    atomic_write_json(p, {"a": 2})
    assert read_json(p) == {"a": 2}
    assert not (tmp_path / "s.json.tmp").exists()


def test_choose_location_fixture():
    sdl = json.loads((FIX / "sdl_SRR29685223.json").read_text())
    loc = choose_location(sdl, "SRR29685223")
    assert loc["url"] == "https://sra-pub-run-odp.s3.amazonaws.com/sra/SRR29685223/SRR29685223"
    assert loc["size"] == 50521414328 and loc["md5"] == "301da90d61e8702e4c81414ded814e02"
    assert not loc["lite"]


def test_choose_location_rules():
    sdl = json.loads((FIX / "sdl_SRR29685223.json").read_text())
    files = sdl["result"][0]["files"]
    # without the normalized file only Lite remains: refused unless allowed, then the free NCBI copy
    sdl["result"][0]["files"] = [f for f in files if f["name"] != "SRR29685223"]
    with pytest.raises(SrastreamError, match="allow-lite"):
        choose_location(sdl, "SRR29685223")
    loc = choose_location(sdl, "SRR29685223", allow_lite=True)
    assert loc["lite"] and loc["service"] == "ncbi" and "sra-downloadb" in loc["url"]
    # pay-required / rehydration-only locations are never used
    sdl["result"][0]["files"] = [{"type": "sra", "name": "X", "size": 1, "md5": "0" * 32,
                                  "locations": [{"service": "gs", "payRequired": True, "link": "https://x"}]}]
    with pytest.raises(SrastreamError, match="no location without"):
        choose_location(sdl, "SRR29685223")
    with pytest.raises(SrastreamError, match="404"):
        choose_location({"result": [{"bundle": "SRR0", "status": 404, "msg": "no data"}]}, "SRR0")
    # an NCBI location ranks after the AWS Open Data copy
    sdl["result"][0]["files"] = [{"type": "sra", "name": "X", "size": 1, "md5": "0" * 32, "locations": [
        {"service": "ncbi", "link": "https://sra-downloadb.be-md.ncbi.nlm.nih.gov/x"},
        {"service": "s3", "link": "https://sra-pub-run-odp.s3.amazonaws.com/sra/X/X"}]}]
    assert "odp" in choose_location(sdl, "X")["url"]


def test_empty_gzip_member_is_valid():
    assert gzip.decompress(gzip.compress(b"", 1, mtime=0)) == b""


def test_cache_bound_writes_back_and_drops_in_windows(tmp_path, monkeypatch):
    """PartialWriter keeps at most two windows of a partial file in the page cache: the write-back of each new window
    is started, the one before is waited for and dropped; a truncation or a checkpoint starts afresh."""
    from srastream import engines, util
    calls = []
    monkeypatch.setattr(util, "write_back", lambda fd, off, n, wait: calls.append(("wb", off, n, wait)))
    monkeypatch.setattr(util, "drop_page_cache", lambda fd, off=0, n=0: calls.append(("drop", off, n)))
    monkeypatch.setattr(engines, "drop_page_cache", lambda fd, off=0, n=0: calls.append(("drop", off, n)))
    monkeypatch.setattr(util.CacheBound, "WINDOW", 100)
    w = engines.PartialWriter(tmp_path / "p", 0)
    for _ in range(5):
        w.write(b"x" * 60)  # 60, 120, 180, 240, 300
    assert calls == [("wb", 0, 120, False), ("wb", 120, 120, False), ("wb", 0, 120, True), ("drop", 0, 120)]
    calls.clear()
    w.truncate(250)
    w.write(b"y" * 120)  # 370: a window past the truncation
    assert calls == [("wb", 250, 120, False)]
    calls.clear()
    w.sync()
    assert calls == [("drop", 0, 0)] and w.cache.kicked == w.cache.dropped == 370
    w.close()
    assert (tmp_path / "p").read_bytes() == b"x" * 250 + b"y" * 120


def test_write_back_and_drop_on_a_real_file(tmp_path):
    """The real calls (sync_file_range via ctypes, posix_fadvise) accept every range and leave the data alone."""
    from srastream import util
    p = tmp_path / "f"
    data = os.urandom(3 << 20)
    fd = os.open(str(p), os.O_WRONLY | os.O_CREAT, 0o644)
    try:
        bound = util.CacheBound(fd, 0, window=1 << 20)
        for i in range(0, len(data), 300_000):
            util.write_all(fd, data[i:i + 300_000])
            bound.advance(min(len(data), i + 300_000))
        util.write_back(fd, 0, len(data), wait=True)
        util.drop_page_cache(fd, 0, len(data))
    finally:
        os.close(fd)
    util.drop_file_cache(p)
    util.drop_file_cache(tmp_path / "missing")
    assert p.read_bytes() == data
    dst = tmp_path / "copy"
    util.copy_durably(p, dst)
    assert dst.read_bytes() == data


# --------------------------------------------------------------------------- v0.2.0

import errno  # noqa: E402
import struct  # noqa: E402
import zlib  # noqa: E402

from srastream import engines  # noqa: E402
from srastream.engines import BGZF_EOF, BgzfInspector, ChunkMismatch, _check_slot_outputs, _digits_sum  # noqa: E402
from srastream.fetch import _changed, choose_locations  # noqa: E402


def _bgzf(data: bytes, block=1000) -> bytes:
    out = []
    for i in range(0, len(data), block):
        raw = data[i:i + block]
        c = zlib.compressobj(1, zlib.DEFLATED, -15)
        cdata = c.compress(raw) + c.flush()
        bsize = 18 + len(cdata) + 8 - 1
        out.append(struct.pack("<BBBBIBBHBBHH", 31, 139, 8, 4, 0, 0, 255, 6, 66, 67, 2, bsize) + cdata +
                   struct.pack("<II", zlib.crc32(raw), len(raw)))
    return b"".join(out) + BGZF_EOF


def test_digits_sum():
    for a, b in ((1, 1), (1, 9), (5, 123), (99, 1001), (999_999, 1_000_002)):
        assert _digits_sum(a, b) == sum(len(str(i)) for i in range(a, b + 1))


def test_bgzf_inspector_framing(tmp_path):
    data = b"".join(b"@x.%d %d length=4\nACGT\n+\nFFFF\n" % (i, i) for i in range(1, 2000))
    z = _bgzf(data)
    b = BgzfInspector()
    for i in range(0, len(z), 777):  # arbitrary pieces
        b.feed(z[i:i + 777])
    assert b.check_complete() is None and b.usize == len(data)
    p = tmp_path / "f"
    p.write_bytes(b"JUNK" + z)
    fd = os.open(str(p), os.O_RDONLY)
    first, last = b.first_and_last_records(fd, 4)
    os.close(fd)
    assert first == [b"@x.1 1 length=4", b"ACGT", b"+", b"FFFF"]
    assert last == [b"@x.1999 1999 length=4", b"ACGT", b"+", b"FFFF"]
    t = BgzfInspector()
    t.feed(z[:-len(BGZF_EOF) - 10])
    assert "trailing bytes" in t.check_complete()
    t = BgzfInspector()
    t.feed(z[:-len(BGZF_EOF)])
    assert "end-of-file" in t.check_complete()
    t = BgzfInspector()
    t.feed(gzip.compress(data))
    assert "BGZF" in t.check_complete()


class _W:
    def __init__(self, path):
        self.path = str(path)


class _Ctx:
    def __init__(self, acc, writers):
        self.accession = acc
        self.writers = writers


def _records(acc, first, last, lens, names=None, seq=lambda i, s, n: "A" * n):
    """{slot: fastq bytes} as fg-sra writes them (bare '+')."""
    out = {}
    for s, n in lens.items():
        out[s] = b"".join(("@%s.%d %s length=%d\n%s\n+\n%s\n" % (
            acc, i, names(i) if names else i, n, seq(i, s, n), "F" * n)).encode() for i in range(first, last + 1))
    return out


def _check(tmp_path, acc, first, last, lens, streams, names_known, names=None, seq=lambda i, s, n: "A" * n):
    lay = Layout()
    lay.add_line(("%s\t%s\n" % (", ".join(str(lens[s]) for s in sorted(lens)),
                                ", ".join("1" for _ in lens))).encode(), last - first + 1)
    lay.anchors = {i: {"name": names(i) if names else str(i),
                       "reads": [(seq(i, s, lens[s]), "F" * lens[s]) for s in sorted(lens)]} for i in (first, last)}
    inspect, writers = {}, {}
    for s, data in streams.items():
        p = tmp_path / ("slot%d" % s)
        z = _bgzf(data)
        p.write_bytes(z)
        b = BgzfInspector()
        b.feed(z)
        assert b.check_complete() is None
        inspect[s], writers[s] = b, _W(p)
    metrics = {"original_names": "false" if names_known else "true"}
    _check_slot_outputs(_Ctx(acc, writers), "t", first, last, lay, metrics, inspect, {s: 0 for s in streams})


def test_slot_checks_accept_correct_output(tmp_path):
    lens = {1: 28, 2: 150}
    _check(tmp_path, "SRR1", 95, 1010, lens, _records("SRR1", 95, 1010, lens), True)
    nm = lambda i: "A00:1:%d" % (i * 7)  # noqa: E731
    _check(tmp_path, "SRR1", 95, 1010, lens, _records("SRR1", 95, 1010, lens, names=nm), False, names=nm)


def test_slot_checks_catch_a_dropped_record(tmp_path):
    lens = {1: 28}
    data = _records("SRR1", 1, 500, lens)[1]
    recs = data.split(b"\n@")
    dropped = b"\n@".join(recs[:200] + recs[201:])
    with pytest.raises(ChunkMismatch, match="uncompressed bytes"):
        _check(tmp_path, "SRR1", 1, 500, lens, {1: dropped}, True)
    # with original names: the slots must agree on the bytes of the names
    lens = {1: 28, 2: 28}
    nm = lambda i: "n%d" % i  # noqa: E731
    st = _records("SRR1", 1, 500, lens, names=nm)
    recs = st[2].split(b"\n@")
    st[2] = b"\n@".join(recs[:200] + recs[201:])
    with pytest.raises(ChunkMismatch, match="same read names"):
        _check(tmp_path, "SRR1", 1, 500, lens, st, False, names=nm)


def test_slot_checks_catch_swapped_equal_length_slots(tmp_path):
    lens = {1: 50, 2: 50}
    seq = lambda i, s, n: ("ACGT"[i % 4] + "C" * (n - 1)) if s == 1 else "G" * n  # noqa: E731
    st = _records("SRR1", 1, 300, lens, seq=seq)
    with pytest.raises(ChunkMismatch, match="first record differs"):
        _check(tmp_path, "SRR1", 1, 300, lens, {1: st[2], 2: st[1]}, True, seq=seq)
    # last record missing (truncated at a record boundary, one spot short)
    st = _records("SRR1", 1, 300, lens, seq=seq)
    short = _records("SRR1", 1, 299, lens, seq=seq)
    with pytest.raises(ChunkMismatch):
        _check(tmp_path, "SRR1", 1, 300, lens, {1: short[1], 2: st[2]}, True, seq=seq)


def test_file_lock_flock_and_contention(tmp_path, monkeypatch):
    a = util.FileLock(tmp_path / "l", "X").acquire(0)
    with pytest.raises(util.Locked, match="locked by another"):
        util.FileLock(tmp_path / "l", "X").acquire(0.6)
    a.release(unlink=True)
    assert not (tmp_path / "l").exists()
    monkeypatch.setenv("SRASTREAM_TEST_FLOCK_ERRNO", "EIO")
    with pytest.raises(SrastreamError, match="cannot lock") as e:
        util.FileLock(tmp_path / "l", "X").acquire(0)
    assert not isinstance(e.value, util.Locked)


@pytest.fixture
def fast_lock(monkeypatch):
    monkeypatch.setattr(util, "HEARTBEAT", 0.2)
    monkeypatch.setattr(util, "STALE_AFTER", 2.0)


@pytest.mark.parametrize("err", ["ENOLCK", "ENOSYS", "EOPNOTSUPP"])
def test_file_lock_fallback(tmp_path, monkeypatch, fast_lock, err):
    monkeypatch.setenv("SRASTREAM_TEST_FLOCK_ERRNO", err)
    a = util.FileLock(tmp_path / "l", "X").acquire(0)
    owner = json.loads((tmp_path / "l.owner").read_text())
    assert owner["pid"] == os.getpid() and owner["host"] == socket.gethostname()
    with pytest.raises(util.Locked, match="pid %d on host" % os.getpid()):
        util.FileLock(tmp_path / "l", "X").acquire(0.6)
    a.release(unlink=True)
    assert sorted(os.listdir(tmp_path)) == []
    # stale: same host, process gone
    p = subprocess.Popen(["true"])
    p.wait()
    (tmp_path / "l.owner").write_text(json.dumps(dict(util.host_identity(), pid=p.pid, token="t")))
    t0 = time.time()
    b = util.FileLock(tmp_path / "l", "X").acquire(0)
    assert time.time() - t0 < 1  # judged by its pid at once
    assert json.loads((tmp_path / "l.owner").read_text())["pid"] == os.getpid()
    b.release()
    # another host, file old (its holder was killed long ago): broken after two heartbeats of watching
    (tmp_path / "l.owner").write_text(json.dumps({"pid": 1, "host": "elsewhere", "token": "u"}))
    old = time.time() - util.STALE_AFTER - 5
    os.utime(tmp_path / "l.owner", (old, old))
    t0 = time.time()
    util.FileLock(tmp_path / "l", "X").acquire(0).release()
    assert time.time() - t0 < util.STALE_AFTER
    assert sorted(os.listdir(tmp_path)) == ["l"]  # no owner, temporary or moved-away files left


def test_lock_fallback_remote_holder_killed_just_now(tmp_path, monkeypatch, fast_lock):
    """A retry on host B right after a SIGKILL on host A must not fail: B waits until the
    staleness of A's (fresh) lock file can be decided, however short --wait is."""
    monkeypatch.setenv("SRASTREAM_TEST_FLOCK_ERRNO", "ENOLCK")
    (tmp_path / "l.owner").write_text(json.dumps({"pid": 1, "host": "nodeA", "token": "a"}))
    t0 = time.time()
    lk = util.FileLock(tmp_path / "l", "X").acquire(0)
    assert util.STALE_AFTER <= time.time() - t0 < util.STALE_AFTER + 3
    assert json.loads((tmp_path / "l.owner").read_text())["host"] == socket.gethostname()
    lk.release()


def test_lock_fallback_live_remote_holder_is_respected(tmp_path, monkeypatch, fast_lock):
    monkeypatch.setenv("SRASTREAM_TEST_FLOCK_ERRNO", "ENOLCK")
    path = tmp_path / "l.owner"
    path.write_text(json.dumps({"pid": 1, "host": "nodeA", "token": "a"}))
    stop = threading.Event()

    def beat():  # the holder on node A refreshes its file
        while not stop.wait(0.2):
            os.utime(path)
    th = threading.Thread(target=beat)
    th.start()
    try:
        t0 = time.time()
        with pytest.raises(util.Locked, match="host nodeA"):
            util.FileLock(tmp_path / "l", "X").acquire(0)
        assert time.time() - t0 >= util.STALE_AFTER  # waited until it could tell
    finally:
        stop.set()
        th.join()
    assert json.loads(path.read_text())["token"] == "a"


def test_lock_fallback_owner_file_is_never_empty(tmp_path, monkeypatch):
    """The owner file appears with its content (tmp file + link), never empty."""
    monkeypatch.setenv("SRASTREAM_TEST_FLOCK_ERRNO", "ENOLCK")
    seen = []
    real_link = os.link

    def link(a, b, **kw):
        real_link(a, b, **kw)
        seen.append(open(b).read())
    monkeypatch.setattr(util.os, "link", link)
    lk = util.FileLock(tmp_path / "l", "X").acquire(0)
    assert seen and json.loads(seen[0])["token"] == lk.owner["token"]
    lk.release(unlink=True)
    assert sorted(os.listdir(tmp_path)) == []


def test_lock_fallback_break_race_gives_the_lock_back(tmp_path, monkeypatch, fast_lock):
    """C judged A's lock stale; meanwhile B broke it and took the lock. C's move of the
    owner file then catches B's file: C must give it back and not acquire."""
    monkeypatch.setenv("SRASTREAM_TEST_FLOCK_ERRNO", "ENOLCK")
    owner = tmp_path / "l.owner"
    infoA = {"pid": 1, "host": "nodeA", "token": "A"}
    owner.write_text(json.dumps(infoA))
    old = time.time() - 3600
    os.utime(owner, (old, old))
    # B breaks A's stale lock and acquires
    b = util.FileLock(tmp_path / "l", "B").acquire(5)
    tokB = b.owner["token"]
    c = util.FileLock(tmp_path / "l", "C")
    # 1. C re-reads before moving: sees B's file, leaves it alone
    c._break_stale("judged earlier", infoA)
    assert json.loads(owner.read_text())["token"] == tokB
    # 2. C's re-read still saw A's file (B came between the re-read and the move)
    calls = []
    real_read = util.FileLock._read_owner

    def read_owner(self):
        if threading.current_thread() is threading.main_thread() and not calls:
            calls.append(1)
            return infoA
        return real_read(self)
    monkeypatch.setattr(util.FileLock, "_read_owner", read_owner)
    c._break_stale("judged earlier", infoA)
    monkeypatch.setattr(util.FileLock, "_read_owner", real_read)
    assert json.loads(owner.read_text())["token"] == tokB  # given back
    with pytest.raises(util.Locked):
        util.FileLock(tmp_path / "l", "C").acquire(0.5)
    b.check()  # B still holds it
    b.release()


def test_lock_fallback_holder_notices_take_over(tmp_path, monkeypatch, fast_lock):
    monkeypatch.setenv("SRASTREAM_TEST_FLOCK_ERRNO", "ENOLCK")
    lost = []
    a = util.FileLock(tmp_path / "l", "X", on_lost=lost.append).acquire(0)
    a.check()
    # a suspended holder: another process broke its lock and holds it now
    (tmp_path / "l.owner").unlink()
    (tmp_path / "l.owner").write_text(json.dumps({"pid": 99, "host": "nodeB", "token": "b"}))
    deadline = time.time() + 5
    while not lost and time.time() < deadline:
        time.sleep(0.05)
    assert lost and "taken over by pid 99 on host nodeB" in lost[0]
    with pytest.raises(util.LockLost):
        a.check()
    a.release(unlink=True)
    assert json.loads((tmp_path / "l.owner").read_text())["token"] == "b"  # not ours to remove


def test_concurrent_lock_file_creation_has_one_holder(tmp_path):
    """The interleaving of two processes creating the owner file at the same time (B between
    creating and filling its file while C moves it away) is handled: the file is complete when it
    appears; C re-reads it, finds a live holder and does not acquire."""
    script = textwrap.dedent("""
        import json, os, sys, threading, time
        os.environ["SRASTREAM_TEST_FLOCK_ERRNO"] = "ENOLCK"
        import srastream.util as u
        u.STALE_AFTER = 1.0
        u.HEARTBEAT = 0.2
        d = sys.argv[1]
        path = os.path.join(d, ".lock")
        with open(path + ".owner", "w") as f:
            json.dump({"pid": 1, "host": "othernode", "start": 1, "token": "A"}, f)
        old = time.time() - 3600
        os.utime(path + ".owner", (old, old))
        c_judged, b_created, c_done = threading.Event(), threading.Event(), threading.Event()
        orig_stale, orig_create = u.FileLock._owner_stale, u.FileLock._create_owner_file
        def stale_hook(self, info, *a):
            r = orig_stale(self, info, *a)
            if threading.current_thread().name == "C" and r and not c_judged.is_set():
                c_judged.set()
                b_created.wait(5)
            return r
        def create_hook(self, data):
            ok = orig_create(self, data)
            if threading.current_thread().name == "B" and ok:
                b_created.set()
                c_done.wait(5)
            return ok
        u.FileLock._owner_stale = stale_hook
        u.FileLock._create_owner_file = create_hook
        got = {}
        def run(name):
            if name == "B":
                c_judged.wait(5)
            try:
                got[name] = u.FileLock(path, name).acquire(3)
            except Exception as e:
                got[name] = e
            if name == "C":
                c_done.set()
        ts = [threading.Thread(target=run, args=(n,), name=n) for n in ("C", "B")]
        [t.start() for t in ts]
        [t.join() for t in ts]
        print(json.dumps(sorted(n for n, v in got.items() if isinstance(v, u.FileLock))))
    """)
    p = subprocess.run([sys.executable, "-c", script, str(tmp_path)], stdout=subprocess.PIPE, text=True,
                       timeout=120, env=dict(os.environ, PYTHONPATH=str(Path(__file__).parent.parent / "src")))
    assert json.loads(p.stdout.strip().splitlines()[-1]) == ["B"]


def test_describe_oserror():
    e = OSError(errno.ENOSPC, os.strerror(errno.ENOSPC), "/x/y")
    assert util.describe_oserror(e) == "No space left on device: /x/y; hint: the file system is full"


def test_changed_validators():
    a = {"etag": '"1"', "last_modified": "Mon"}
    assert not _changed(a, dict(a))
    assert _changed(a, {"etag": '"2"', "last_modified": "Tue"})
    assert not _changed(a, {"etag": '"2"', "last_modified": "Mon"})  # per-server ETags, same Last-Modified
    assert _changed({"etag": '"1"'}, {"etag": '"2"'})
    assert not _changed({}, a) and not _changed(a, {})


def test_choose_locations_sources():
    sdl = json.loads((FIX / "sdl_SRR29685223.json").read_text())
    f = [x for x in sdl["result"][0]["files"] if x["name"] == "SRR29685223"][0]
    f["locations"].append({"service": "ncbi", "link": "https://sra-downloadb.be-md.ncbi.nlm.nih.gov/x/SRR29685223"})
    f["locations"].append({"service": "s3", "payRequired": True, "link": "https://sra-pub-src-1.s3.amazonaws.com/x"})
    locs = choose_locations(sdl, "SRR29685223")
    assert [l["source"] for l in locs] == ["aws", "ncbi"] and "odp" in locs[0]["url"]
    assert [l["source"] for l in choose_locations(sdl, "SRR29685223", source="ncbi")] == ["ncbi"]
    assert [l["source"] for l in choose_locations(sdl, "SRR29685223", source="aws")] == ["aws"]
    # normalized only on AWS: --source ncbi has only Lite, refused without --allow-lite
    f["locations"] = f["locations"][:1]
    with pytest.raises(SrastreamError, match="from ncbi.*allow-lite"):
        choose_locations(sdl, "SRR29685223", source="ncbi")
    locs = choose_locations(sdl, "SRR29685223", allow_lite=True, source="ncbi")
    assert locs[0]["lite"]
    # auto never mixes the normalized file with Lite
    assert [l["lite"] for l in choose_locations(sdl, "SRR29685223", allow_lite=True)] == [False]


def test_choose_locations_skips_other_sra_files():
    """SDL also lists other files of type 'sra' for some runs, e.g. the submitted aligned
    archive ACC.sraalign (no qualities, on NCBI's servers; a different file). It used to be
    taken for SRA Lite and, listed first, downloaded with --source ncbi --allow-lite and
    saved as ACC.sralite. (SDL response of SRR2584863, trimmed.)"""
    acc = "SRR2584863"
    sdl = {"version": "2", "result": [{"bundle": acc, "status": 200, "msg": "ok", "files": [
        {"type": "fastq", "name": "Ara-3_R1.fastq.gz", "size": 179679089, "md5": "c" * 32,
         "locations": [{"service": "s3", "rehydrationRequired": True}]},
        {"type": "sra", "name": acc, "size": 302057279, "md5": "c486ca786ca83ec3cef04b7e32e1aa08",
         "locations": [{"service": "s3", "link": "https://sra-pub-run-odp.s3.amazonaws.com/sra/%s/%s" % (acc, acc)}]},
        {"type": "sra", "name": acc + ".sraalign", "size": 215411005, "md5": "ac963a335a6b94f43cca8b28e3079922",
         "noqual": True, "locations": [{"service": "ncbi", "link": "https://sra-downloadb.be-md.ncbi.nlm.nih.gov/"
                                                                   "sos1/sra-pub-ra-1/x/%s.sraalign.1" % acc}]},
        {"type": "sra", "name": acc + ".sralite", "size": 120653311, "md5": "765d5793fee2e753b74f03940ba44db1",
         "noqual": True, "locations": [
             {"service": "ncbi", "link": "https://sra-downloadb.be-md.ncbi.nlm.nih.gov/sos12/x/%s.sralite.1" % acc},
             {"service": "gs", "payRequired": True, "link": "https://storage.googleapis.com/x/%s.zq.1" % acc}]}]}]}
    locs = choose_locations(sdl, acc, allow_lite=True, source="ncbi")
    assert [(l["name"], l["lite"]) for l in locs] == [(acc + ".sralite", True)]
    assert [l["name"] for l in choose_locations(sdl, acc)] == [acc]
    with pytest.raises(SrastreamError, match="allow-lite"):
        choose_locations(sdl, acc, source="ncbi")
    # the normalized file under the name ACC.sra is accepted as well
    sdl["result"][0]["files"][1]["name"] = acc + ".sra"
    assert choose_location(sdl, acc)["md5"] == "c486ca786ca83ec3cef04b7e32e1aa08"


FAKE_NOISY = """#!/bin/sh
# writes 1 MB to stderr before (and while) producing its output
head -c 1000000 /dev/zero | tr '\\\\0' 'w' >&2
%s
"""


def test_child_stderr_is_drained_concurrently(tmp_path, monkeypatch):
    """A child writing more than a pipe buffer to stderr before its stdout is done used to deadlock."""
    from srastream.archive import scan_layout
    d = tmp_path / "bin"
    d.mkdir()
    (d / "vdb-dump").write_text(FAKE_NOISY % "for i in 1 2 3; do printf '28, 150\\t1, 1\\n'; done")
    (d / "pigz").write_text(FAKE_NOISY % "cat")
    for f in d.iterdir():
        f.chmod(0o755)
    env = dict(os.environ, PATH="%s:%s" % (d, os.environ.get("PATH", "")))
    res = {}

    def scan():
        res["lay"] = scan_layout(Path("x.sra"), 1, 3, env)

    def gz():
        w = engines.PartialWriter(tmp_path / "part", 0)
        ctx = engines.Context(Path("x.sra"), "x", env, tmp_path, {1: w}, 1, 1, False)
        ctx.pigz = str(d / "pigz")
        g = engines._Gzipper(ctx, 1, 1)
        g.write(b"hello\n" * 100_000)
        g.close()
        w.close()
        res["gz"] = (tmp_path / "part").read_bytes()
    for fn in (scan, gz):
        t = threading.Thread(target=fn, daemon=True)
        t.start()
        t.join(30)
        assert not t.is_alive(), "%s deadlocked" % fn.__name__
    assert res["lay"].spots == 3 and res["gz"] == b"hello\n" * 100_000


@pytest.mark.parametrize("seed", range(6))
def test_count_lines_matches_counter(seed):
    """count_lines (one comparison per block of identical lines) counts like collections.Counter
    over the lines, whatever the block boundaries and line mix."""
    import collections
    import threading
    from srastream.archive import count_lines
    rnd = random.Random(seed)
    common = b"28, 90\t1, 1"
    odd = [b"28, 0\t1, 0", b"28, 91\t1, 1", b"", b"4, 280, 0, 0\t0, 1, 0, 1"]
    lines = [common if rnd.random() < 0.97 else rnd.choice(odd) for _ in range(rnd.randrange(1, 400_000))]
    if seed == 0:
        lines = [common] * 300_000  # the fast path only
    data = b"\n".join(lines) + (b"\n" if seed % 2 else b"")  # with and without a final newline
    r, w = os.pipe()

    def feed():
        pos = 0
        while pos < len(data):
            n = rnd.randrange(1, 300_000)
            os.write(w, data[pos:pos + n])
            pos += n
        os.close(w)
    t = threading.Thread(target=feed)
    t.start()
    got = count_lines(r)
    t.join()
    os.close(r)
    want = collections.Counter(lines)
    if not (seed % 2) and lines[-1] == b"":
        del want[b""]
        want.update({b"": lines.count(b"") - 1} if lines.count(b"") > 1 else {})
    assert +got == +want


FAKE_VDB_DUMP = """#!/bin/sh
# fake 'vdb-dump -n -C READ_LEN,READ_TYPE -f tab -R A-B': every 7th spot has an empty second read
for a in "$@"; do case "$a" in *-*) r="$a";; esac; done
seq "${r%%-*}" "${r##*-}" | awk '{ if ($1 % 7 == 0) print "28, 0\\t1, 0"; else print "28, 90\\t1, 1" }'
"""


def test_parallel_layout_scan_equals_single(tmp_path, monkeypatch):
    from srastream import archive
    d = tmp_path / "bin"
    d.mkdir()
    (d / "vdb-dump").write_text(FAKE_VDB_DUMP)
    (d / "vdb-dump").chmod(0o755)
    env = dict(os.environ, PATH="%s:%s" % (d, os.environ.get("PATH", "")))
    monkeypatch.setattr(archive, "SCAN_PART_MIN_SPOTS", 1000)
    one = archive.scan_layout(Path("x.sra"), 5, 20_004, env)
    assert one.spots == 20_000 and one.empty == {2: 2857}
    for parts in (2, 3, 7, 50):
        lay = archive.scan_layout(Path("x.sra"), 5, 20_004, env, parts=parts)
        assert lay.to_json() == one.to_json() and lay.signatures == one.signatures
        assert lay.lendigits == one.lendigits and lay.describe() == one.describe()
    # a failing part fails the scan
    (d / "vdb-dump").write_text("#!/bin/sh\necho broken >&2\nexit 3\n")
    with pytest.raises(SrastreamError, match="broken"):
        archive.scan_layout(Path("x.sra"), 5, 20_004, env, parts=4)


# --------------------------------------------------------------------------- v0.3.0

def test_parse_read_specs_compares_real_paths(tmp_path):
    (tmp_path / "o" / "sub").mkdir(parents=True)
    with pytest.raises(SrastreamError, match="same DEST"):
        parse_read_specs(["1=%s/o/x.fq.gz" % tmp_path, "2=%s/o/sub/../x.fq.gz" % tmp_path])
    (tmp_path / "link").symlink_to(tmp_path / "o")
    with pytest.raises(SrastreamError, match="same DEST"):
        parse_read_specs(["1=%s/o/x.fq.gz" % tmp_path, "2=%s/link/x.fq.gz" % tmp_path])


def _alive(pid):
    try:
        with open("/proc/%d/stat" % pid) as f:
            return f.read().rsplit(")", 1)[1].split()[0] != "Z"
    except OSError:
        return False


# a driver like bioconda's sratools: forks the real program and waits for it, without
# passing signals on; the "real program" writes its pid and runs for a long time
FAKE_DRIVER = """#!/bin/sh
sh -c 'echo $$ > "$1"; exec sleep 300' sh "$1" &
wait
"""


def _driver(tmp_path):
    d = tmp_path / "bin"
    d.mkdir(exist_ok=True)
    (d / "driver").write_text(FAKE_DRIVER)
    (d / "driver").chmod(0o755)
    return str(d / "driver")


def _wait_file(path, timeout=10):
    deadline = time.time() + timeout
    while time.time() < deadline:
        if path.exists() and path.read_text().strip():
            return int(path.read_text())
        time.sleep(0.02)
    raise AssertionError("%s not written" % path)


def test_terminate_kills_the_grandchildren_of_a_driver(tmp_path):
    p = util.popen([_driver(tmp_path), tmp_path / "pid"])
    grandchild = _wait_file(tmp_path / "pid")
    assert os.getpgid(grandchild) == p.pid  # the child's own process group
    util.terminate([p], grace=2)
    deadline = time.time() + 5
    while _alive(grandchild) and time.time() < deadline:
        time.sleep(0.05)
    assert not _alive(grandchild)


def test_terminate_all_covers_children_of_every_thread(tmp_path):
    procs = []
    for i in range(3):
        t = threading.Thread(target=lambda i=i: procs.append(util.popen([_driver(tmp_path), tmp_path / str(i)])))
        t.start()
        t.join()
    pids = [_wait_file(tmp_path / str(i)) for i in range(3)]
    util.terminate_all(grace=2)
    deadline = time.time() + 5
    while any(map(_alive, pids)) and time.time() < deadline:
        time.sleep(0.05)
    assert not any(map(_alive, pids))


def test_supervised_child_exit_status_and_signals(tmp_path):
    assert util.popen(["sh", "-c", "exit 3"]).wait() == 3
    assert util.popen(["sh", "-c", "kill -TERM $$"]).wait() == -signal.SIGTERM
    # SIGPIPE is back to its default in the child (a writer to a closed pipe dies, as without srastream)
    p = util.popen(["yes"], stdout=subprocess.PIPE)
    p.stdout.read(10)
    p.stdout.close()
    assert p.wait(10) == -signal.SIGPIPE


def test_children_of_a_driver_die_with_a_sigkilled_parent(tmp_path):
    script = textwrap.dedent("""
        import sys, time
        from srastream.util import popen
        procs = [popen([sys.argv[1], sys.argv[2] + str(i)]) for i in range(5)]
        print("started", flush=True)
        time.sleep(300)
    """)
    drv = _driver(tmp_path)
    p = subprocess.Popen([sys.executable, "-c", script, drv, str(tmp_path / "pid")], stdout=subprocess.PIPE,
                         text=True, env=dict(os.environ, PYTHONPATH=str(Path(__file__).parent.parent / "src")))
    assert p.stdout.readline().strip() == "started"
    pids = [_wait_file(tmp_path / ("pid%d" % i)) for i in range(5)]
    p.kill()
    p.wait()
    deadline = time.time() + 5
    while any(map(_alive, pids)) and time.time() < deadline:
        time.sleep(0.05)
    assert not any(map(_alive, pids)), "the driver's children survived the SIGKILL of srastream"


def test_layout_scan_memory_does_not_grow_with_distinct_lines():
    """Strongly variable read lengths: one distinct READ_LEN line per spot."""
    import tracemalloc
    from srastream.archive import count_lines
    n = 300_000
    data = b"".join(b"28, %d\t1, 1\n" % (i % 100_000 + 1) for i in range(n))
    r, w = os.pipe()
    t = threading.Thread(target=lambda: (util.write_all(w, data), os.close(w)))
    t.start()
    lay = Layout()
    tracemalloc.start()
    count_lines(r, lay.add_line)
    peak = tracemalloc.get_traced_memory()[1]
    tracemalloc.stop()
    t.join()
    os.close(r)
    assert lay.spots == n and lay.maxlen[2] == 100_000 and lay.minlen[2] == 1
    assert lay.bases[2] == sum(i % 100_000 + 1 for i in range(n))
    assert peak < 40 << 20, "scan used %d MB" % (peak >> 20)


def test_layout_merge_equals_one_layout():
    lines = [b"28, 90\t1, 1", b"28, 0\t1, 0", b"8, 26, 91\t0, 1, 1", b"28, 91\t1, 1"] * 5
    one = Layout()
    for ln in lines:
        one.add_line(ln, 3)
    a, b = Layout(), Layout()
    for i, ln in enumerate(lines):
        (a if i % 3 else b).add_line(ln, 3)
    a.merge(b)
    assert a.describe() == one.describe() and a.to_json() == one.to_json() and a.lendigits == one.lendigits


def test_gzipper_with_a_failing_output_does_not_hang(tmp_path, monkeypatch):
    """ENOSPC on the partial file while pigz runs: the drain fails, pigz must not block the
    writer feeding it (it used to: the relay blocked on pigz's stdin forever)."""
    from srastream import engines
    if not __import__("shutil").which("pigz"):
        pytest.skip("pigz not on PATH")
    monkeypatch.setenv("SRASTREAM_TEST_FAIL", "partial_write:2:ENOSPC")
    monkeypatch.setattr(util, "_fail_counts", {})
    w = engines.PartialWriter(tmp_path / "part", 0)
    ctx = engines.Context(Path("x.sra"), "x", dict(os.environ), tmp_path, {1: w}, 1, 1, False)
    g = engines._Gzipper(ctx, 1, 1)
    res = {}

    def feed():
        try:
            for _ in range(2000):  # ~200 MB of input, random enough to give pigz output
                g.write(os.urandom(1 << 16) + b"\n" * (1 << 16))
        except OSError as e:
            res["err"] = e
    t = threading.Thread(target=feed, daemon=True)
    t.start()
    deadline = time.time() + 30
    while g.problem() is None and time.time() < deadline:
        time.sleep(0.05)
    assert "No space left on device" in g.problem()
    t.join(15)
    assert not t.is_alive(), "the writer feeding pigz is blocked"
    assert isinstance(res.get("err"), BrokenPipeError)
    util.terminate([g.proc])
    w.close()


def test_check_accession():
    from srastream.fetch import check_accession
    assert check_accession("srr23997135") == "SRR23997135"
    assert check_accession("ERR1") == "ERR1" and check_accession("DRR000001") == "DRR000001"
    for bad in (".", "..", "../x", "SRR1/..", "", "SRR", "SRR12a", "SRR1.1", "x"):
        with pytest.raises(SrastreamError, match="invalid accession"):
            check_accession(bad)
    for other in ("SRX19851029", "GSM7127812", "SRP123", "PRJNA1", "ERX1", "SAMN1"):
        with pytest.raises(SrastreamError, match="not a run accession"):
            check_accession(other)


def test_require_programs_lists_all_missing(monkeypatch):
    monkeypatch.setenv("PATH", "/nonexistent")
    with pytest.raises(SrastreamError) as e:
        util.require_programs(["vdb-dump", "fastq-dump", "fg-sra"])
    msg = str(e.value)
    assert "vdb-dump, fastq-dump, fg-sra" in msg and "bioconda" in msg and "--engine fastq-dump" in msg


def test_offline_settings_have_a_guid(tmp_path):
    from srastream.archive import offline_env
    env = offline_env(tmp_path)
    text = Path(env["NCBI_SETTINGS"]).read_text()
    assert text.startswith('/LIBS/GUID = "') and '/repository/remote/disabled = "true"' in text
    assert sorted(os.listdir(tmp_path)) == ["srastream-offline.mkfg"]


@pytest.mark.parametrize("argv,msg", [
    (["dump", "x", "--workdir", "s", "--read", "1=a", "--threads", "abc"], "expected a positive integer, got 'abc'"),
    (["dump", "x", "--workdir", "s", "--read", "1=a", "--level", "0"], "must be 1-9"),
    (["fetch", "SRR1", "--outdir", "o", "--size", "0"], "must be a positive integer"),
    (["fetch", "SRR1", "--outdir", "o", "--size", "-5"], "must be a positive integer"),
    (["info", "x", "--spots", "-5"], "must not be negative"),
])
def test_cli_usage_errors(argv, msg, capsys):
    from srastream import cli
    with pytest.raises(SystemExit) as e:
        cli.build_parser().parse_args(argv)
    assert e.value.code == 2
    err = capsys.readouterr().err
    assert msg in err and "_positive_int" not in err


def test_cli_verbose_after_the_subcommand():
    from srastream import cli
    a = cli.build_parser().parse_args(["dump", "x", "--workdir", "s", "--read", "1=a", "-v"])
    assert a.verbose
    a = cli.build_parser().parse_args(["-v", "info", "x"])
    assert a.verbose
    a = cli.build_parser().parse_args(["info", "x"])
    assert not getattr(a, "verbose", False)


# --------------------------------------------------------------------------- locks, checksums, signals

def test_lock_fallback_other_pid_namespace_waits_for_staleness(tmp_path, monkeypatch, fast_lock):
    """A holder on this host but in another PID namespace (same host name, e.g. a container): its pid
    means nothing here, so its lock is judged by its heartbeat, not broken at once."""
    monkeypatch.setenv("SRASTREAM_TEST_FLOCK_ERRNO", "ENOLCK")
    p = subprocess.Popen(["true"])
    p.wait()  # a pid that is not running here
    owner = tmp_path / "l.owner"
    owner.write_text(json.dumps(dict(util.host_identity(), pidns="pid:[1]", pid=p.pid, start=1, token="a")))
    stop = threading.Event()

    def beat():  # the holder in the other namespace is alive and refreshes its file
        while not stop.wait(0.2):
            os.utime(owner)
    th = threading.Thread(target=beat)
    th.start()
    try:
        with pytest.raises(util.Locked, match="pid %d" % p.pid):
            util.FileLock(tmp_path / "l", "X").acquire(0)
    finally:
        stop.set()
        th.join()
    assert json.loads(owner.read_text())["token"] == "a"
    # the same holder, gone: broken once its file has not been refreshed for STALE_AFTER
    t0 = time.time()
    util.FileLock(tmp_path / "l", "X").acquire(0).release()
    assert time.time() - t0 >= util.STALE_AFTER
    assert util.same_host(util.host_identity()) and not util.same_host(json.loads(json.dumps(
        dict(util.host_identity(), pidns="pid:[1]"))))


def test_process_gone_needs_the_same_host_identity():
    me = dict(util.host_identity(), pid=os.getpid(), start=util._proc_start(os.getpid()))
    assert not util.process_gone(me)
    p = subprocess.Popen(["true"])
    p.wait()
    assert util.process_gone(dict(me, pid=p.pid, start=None))
    assert not util.process_gone(dict(me, pid=p.pid, start=None, host="elsewhere"))
    assert not util.process_gone(dict(me, pid=p.pid, start=None, pidns="pid:[1]"))
    assert not util.process_gone(dict(me, pid=p.pid, start=None, boot_id=None))


def test_lock_heartbeat_after_release_raises_nothing(tmp_path, monkeypatch):
    """The heartbeat thread read the token of a lock released meanwhile (TypeError)."""
    monkeypatch.setenv("SRASTREAM_TEST_FLOCK_ERRNO", "ENOLCK")
    monkeypatch.setattr(util, "HEARTBEAT", 0.0005)
    errors = []
    monkeypatch.setattr(threading, "excepthook", lambda a: errors.append(a.exc_value))
    for _ in range(300):
        lk = util.FileLock(tmp_path / "l", "X").acquire(1)
        time.sleep(0.0007)
        lk.release(unlink=True)
    lk = util.FileLock(tmp_path / "l", "X").acquire(1)
    token = lk.token
    lk.release(unlink=True)
    assert lk._still_mine(token) is False and lk.lost is None  # released: not a loss
    lk.check()
    time.sleep(0.2)
    assert errors == []


def test_lock_release_removes_leftovers_of_killed_processes(tmp_path, monkeypatch):
    monkeypatch.setenv("SRASTREAM_TEST_FLOCK_ERRNO", "ENOLCK")
    for name in ("l.owner.tmp.123.ab", "l.owner.stale.456.cd"):
        (tmp_path / name).write_text("{}")
    lk = util.FileLock(tmp_path / "l", "X").acquire(0)
    lk.release(unlink=True)
    assert sorted(os.listdir(tmp_path)) == ["l.owner.stale.456.cd", "l.owner.tmp.123.ab"]  # too recent
    monkeypatch.setattr(util, "STALE_AFTER", 0.01)
    time.sleep(0.05)
    util.FileLock(tmp_path / "l", "X").acquire(0).release(unlink=True)
    assert os.listdir(tmp_path) == []


def test_atomic_write_before_replace_can_prevent_it(tmp_path):
    p = tmp_path / "s.json"
    atomic_write_json(p, {"a": 1}, tmp=tmp_path / "s.json.tmp.x")

    def lost():
        raise util.LockLost("lost")
    with pytest.raises(util.LockLost):
        atomic_write_json(p, {"a": 2}, tmp=tmp_path / "s.json.tmp.x", before_replace=lost)
    assert read_json(p) == {"a": 1} and sorted(os.listdir(tmp_path)) == ["s.json"]


def test_partial_writer_guard_checksums_and_close(tmp_path):
    import zlib
    from srastream.engines import PartialWriter
    lost = []

    def guard():
        if lost:
            raise util.LockLost("lost")
    w = PartialWriter(tmp_path / "p", 0, guard=guard)
    w.write(b"abc")
    w.write(b"def")
    assert w.checkpoint() == (0, 6, zlib.crc32(b"abcdef"))
    w.write(b"xyz")
    w.truncate(6)  # chunk redone: the range starts again at the checkpoint
    w.write(b"ghi")
    assert w.checkpoint() == (6, 9, zlib.crc32(b"ghi"))
    lost.append(1)
    with pytest.raises(util.LockLost):
        w.write(b"late")
    with pytest.raises(util.LockLost):
        w.truncate(0)
    assert w.close() and w.fd is None
    with pytest.raises(OSError):
        w.write(b"after close")
    assert (tmp_path / "p").read_bytes() == b"abcdefghi"


def test_check_ranges_finds_changed_bytes_and_copies(tmp_path):
    import zlib
    from srastream.dump import _check_ranges
    data = os.urandom(3000)
    p = tmp_path / "p"
    p.write_bytes(data)
    ranges = [[1000, zlib.crc32(data[:1000])], [2500, zlib.crc32(data[1000:2500])], [3000, zlib.crc32(data[2500:])]]
    assert _check_ranges(p, ranges) is None
    fd = os.open(str(tmp_path / "copy"), os.O_WRONLY | os.O_CREAT, 0o644)
    try:
        assert _check_ranges(p, ranges[:2], copy_to=fd) is None
    finally:
        os.close(fd)
    assert (tmp_path / "copy").read_bytes() == data[:2500]  # the checked prefix only
    bad = bytearray(data)
    bad[1700] ^= 1
    p.write_bytes(bytes(bad))
    assert _check_ranges(p, ranges) == (1000, 2500)
    p.write_bytes(data[:2000])
    assert _check_ranges(p, ranges) == (1000, 2500)  # cut short


def test_supervisor_passes_on_sigkill_and_the_message_names_it(tmp_path):
    p = util.popen(["sh", "-c", "kill -KILL $$"])
    assert p.wait(10) == -signal.SIGKILL
    assert util.describe_exit(-9) == "was killed by signal 9 (SIGKILL) - out of memory?"
    assert util.describe_exit(-15) == "was killed by signal 15 (SIGTERM)"
    assert util.describe_exit(3) == "failed with exit code 3"
    with pytest.raises(SrastreamError, match=r"killed by signal 9 \(SIGKILL\) - out of memory"):
        util.run_capture(["sh", "-c", "kill -KILL $$"])


def test_a_killed_supervisor_takes_its_program_along(tmp_path):
    """SIGKILL of the supervisor itself: the program in its group is killed when srastream
    notices (it used to run on until it finished)."""
    p = util.popen([_driver(tmp_path), tmp_path / "pid"])
    grandchild = _wait_file(tmp_path / "pid")
    os.kill(p.pid, signal.SIGKILL)
    assert p.wait(10) == -signal.SIGKILL
    deadline = time.time() + 5
    while _alive(grandchild) and time.time() < deadline:
        time.sleep(0.05)
    assert not _alive(grandchild)


def test_fifo_reader_that_never_started_closes_its_fifo(tmp_path):
    from srastream.engines import FifoReader
    before = len(os.listdir("/proc/self/fd"))
    r = FifoReader(tmp_path / "f", lambda data: None, "relay-test")
    assert len(os.listdir("/proc/self/fd")) == before + 1
    r.discard()
    assert len(os.listdir("/proc/self/fd")) == before and r.fd is None


@pytest.fixture
def keep_signal_handlers():
    saved = {s: signal.getsignal(s) for s in (signal.SIGTERM, signal.SIGINT)}
    yield
    for s, h in saved.items():
        signal.signal(s, h)


def test_cli_exit_statuses(tmp_path, monkeypatch, keep_signal_handlers, capsys):
    from srastream import cli, info
    # invalid command lines found after parsing: 2, as argparse's own
    assert cli.main(["dump", "x", "--workdir", str(tmp_path / "s"), "--read", "1"]) == 2
    assert cli.main(["fetch", "SRX1", "--outdir", str(tmp_path / "o")]) == 2
    assert not (tmp_path / "s").exists() and not (tmp_path / "o").exists()

    def broken(*a, **k):
        raise BrokenPipeError()
    monkeypatch.setattr(info, "info", broken)  # e.g. 'srastream info X | head'
    assert cli.main(["info", "x"]) == 0


def test_oom_kill_counter_of_the_cgroup(tmp_path, monkeypatch):
    """The out-of-memory killer's count for our memory cgroup (v1 and v2 layouts), used to say so when an
    engine died of it (a driver program such as bioconda's sra-tools hides how its child ended)."""
    proc = tmp_path / "cgroup"
    proc.write_text("4:memory:/job/step\n0::/\n")
    d = tmp_path / "fs" / "memory" / "job" / "step"
    d.mkdir(parents=True)
    (d / "memory.oom_control").write_text("oom_kill_disable 0\nunder_oom 0\noom_kill 3\n")
    assert util.oom_kills(str(proc), str(tmp_path / "fs")) == 3
    proc.write_text("0::/job/step\n")
    v2 = tmp_path / "fs" / "job" / "step"
    v2.mkdir(parents=True)
    (v2 / "memory.events").write_text("low 0\nhigh 0\nmax 2\noom 1\noom_kill 1\n")
    assert util.oom_kills(str(proc), str(tmp_path / "fs")) == 1
    assert util.oom_kills(str(tmp_path / "missing"), str(tmp_path / "fs")) is None
    monkeypatch.setattr(util, "oom_kills", lambda: 5)
    assert util.oom_note(None) == "" and util.oom_note(5) == ""
    assert "out-of-memory killer killed 2 processes of this job" in util.oom_note(3)


# --------------------------------------------------------------------------- lock modes, generations, take-over

def test_flock_holder_keeps_an_owner_file_that_a_process_without_flock_respects(tmp_path, monkeypatch, fast_lock):
    """A holder with flock did not create the owner file, and a process for which flock fails (ENOLCK, e.g.
    NFS whose lock daemon does not answer) looks only at the owner file: both held the lock at once."""
    a = util.FileLock(tmp_path / "l", "X").acquire(0)
    owner = json.loads((tmp_path / "l.owner").read_text())
    assert a.kind == "flock" and owner["token"] == a.token and owner["lock"] == "flock"
    monkeypatch.setenv("SRASTREAM_TEST_FLOCK_ERRNO", "ENOLCK")
    with pytest.raises(util.Locked, match="pid %d on host" % os.getpid()):
        util.FileLock(tmp_path / "l", "X").acquire(0.6)
    a.check()
    a.release(unlink=True)
    assert sorted(os.listdir(tmp_path)) == []


def test_flock_acquirer_respects_a_live_owner_file(tmp_path, monkeypatch, fast_lock):
    """The other way round: a holder without flock (lock file only), then a process whose flock works."""
    monkeypatch.setenv("SRASTREAM_TEST_FLOCK_ERRNO", "ENOLCK")
    a = util.FileLock(tmp_path / "l", "X").acquire(0)
    monkeypatch.delenv("SRASTREAM_TEST_FLOCK_ERRNO")
    with pytest.raises(util.Locked, match="pid %d on host" % os.getpid()) as e:
        util.FileLock(tmp_path / "l", "X").acquire(0.6)
    assert "flock is not available" not in str(e.value)
    assert json.loads((tmp_path / "l.owner").read_text())["token"] == a.token
    a.check()
    a.release(unlink=True)
    b = util.FileLock(tmp_path / "l", "X").acquire(0)  # free now
    b.release(unlink=True)
    assert sorted(os.listdir(tmp_path)) == []


def test_node_local_flock_is_backed_by_the_owner_file(tmp_path, monkeypatch, fast_lock):
    """flock that works only within a node: here it never conflicts. The owner file keeps a live holder on
    another node apart; once that holder's file is stale it is taken over, and the holder notices."""
    monkeypatch.setattr(util, "_flock", lambda fd, op: None)
    lost = []
    a = util.FileLock(tmp_path / "l", "A", on_lost=lost.append).acquire(0)
    with pytest.raises(util.Locked):
        util.FileLock(tmp_path / "l", "B").acquire(0.6)  # same host, A is alive
    a._stop.set()  # A is suspended: its heartbeat stops ...
    a._beat.join(5)
    a._stop = threading.Event()  # ... while A itself still takes the lock for its own
    info = json.loads((tmp_path / "l.owner").read_text())
    info["host"] = "nodeA"  # ... and runs on another node, so its pid cannot be checked here
    (tmp_path / "l.owner").write_text(json.dumps(info))
    t0 = time.time()
    b = util.FileLock(tmp_path / "l", "B").acquire(0)
    assert time.time() - t0 >= util.STALE_AFTER and b.kind == "flock"
    with pytest.raises(util.LockLost, match="taken over by pid %d" % os.getpid()):
        a.check()
    a.release(unlink=True)  # not ours any more: nothing removed
    assert json.loads((tmp_path / "l.owner").read_text())["token"] == b.token and (tmp_path / "l").exists()
    b.release(unlink=True)
    assert sorted(os.listdir(tmp_path)) == []


def test_lock_release_removes_fresh_leftovers_of_gone_processes_on_this_host(tmp_path, monkeypatch):
    """Temporary and moved-away owner files of a process killed a moment ago used to keep the directory from
    being removed for STALE_AFTER: those of a process on this host that is gone (and our own) are removed at
    once; those of a live process or of another host only once they are old."""
    dead = subprocess.Popen(["true"])
    dead.wait()
    key = util._host_key()
    names = {"dead": "l.owner.tmp.%d.None.%s.ab" % (dead.pid, key),
             "ours": "l.owner.stale.%s.cd" % util._creator_tag(),
             "live": "l.owner.tmp.1.%s.%s.ef" % (util._proc_start(1), key),
             "remote": "l.owner.tmp.%d.None.%s.gh" % (dead.pid, "0" * 8)}
    for n in names.values():
        (tmp_path / n).write_text("{}")
    util.FileLock(tmp_path / "l", "X").acquire(0).release(unlink=True)
    assert sorted(os.listdir(tmp_path)) == sorted([names["live"], names["remote"]])


def _dumper(tmp_path):
    from srastream import dump as dmp
    sra = tmp_path / "SRR1.sra"
    sra.write_bytes(b"x")
    st = tmp_path / "st"
    st.mkdir()
    d = dmp.Dumper(sra, st, {1: tmp_path / "o1.fq.gz", 2: tmp_path / "o2.fq.gz"}, 1, 10, 1, "fastq-dump")
    d.lock = util.FileLock(st / ".lock", "X").acquire(0)
    d.gen = d.lock.token.rsplit("-", 1)[-1]
    return dmp, d, st


def test_take_over_by_rename_has_one_winner(tmp_path, monkeypatch):
    """Two runs adopting the same checkpoint at once (possible only if the lock failed) used to continue in the
    same files, and one could write into the other's DESTs after its hand-over. The files are renamed to the
    run's own generation first: the run that loses a rename stops (75) and leaves the file alone."""
    dmp, d, st = _dumper(tmp_path)
    for s in (1, 2):
        (st / dmp._partial_name(s, "old")).write_bytes(b"abc")
    state = {"generation": "old", "holder": {"released": True}, "params": {"slots": [1, 2]},
             "partials": {"1": 3, "2": 3}}
    paths = d._checkpoint_partials(state)
    real = os.rename

    def rename(a, b):
        if a.endswith(dmp._partial_name(2, "old")):  # another run takes slot 2 first
            real(a, str(st / dmp._partial_name(2, "other")))
        real(a, b)
    monkeypatch.setattr(os, "rename", rename)
    with pytest.raises(util.Locked, match="used by another srastream process at the same time"):
        d._adopt(state, paths)
    monkeypatch.setattr(os, "rename", real)
    assert d.state is None  # no release is recorded for it
    assert (st / dmp._partial_name(2, "other")).read_bytes() == b"abc"
    assert (st / dmp._partial_name(1, d.gen)).read_bytes() == b"abc"
    on_disk = read_json(st / "state.json")
    assert on_disk["generation"] == d.gen and on_disk["taking_over"] == {
        "1": dmp._partial_name(1, "old"), "2": dmp._partial_name(2, "old")}
    d.lock.release()


def test_checkpoint_partials_found_under_their_old_names_after_a_kill_while_renaming(tmp_path):
    dmp, d, st = _dumper(tmp_path)
    (st / dmp._partial_name(1, "new")).write_bytes(b"abc")
    (st / dmp._partial_name(2, "old")).write_bytes(b"abcd")
    state = {"generation": "new", "params": {"slots": [1, 2]}, "partials": {"1": 3, "2": 3},
             "taking_over": {"1": dmp._partial_name(1, "old"), "2": dmp._partial_name(2, "old")}}
    assert d._checkpoint_partials(state) == {1: st / dmp._partial_name(1, "new"), 2: st / dmp._partial_name(2, "old")}
    state["taking_over"]["2"] = "../x"  # only names of partial files in STAGING
    assert d._checkpoint_partials(state) is None
    d.lock.release()


def test_drop_files_keeps_only_the_named_ones(tmp_path):
    dmp, d, st = _dumper(tmp_path)
    names = [dmp._partial_name(1, "aaaa"), dmp._partial_name(2, "aaaa"), dmp._partial_name(1, "bbbb"),
             "state.json.tmp.bbbb", "state.json", ".srastream-staging", "srastream-offline.mkfg"]
    for n in names:
        (st / n).write_bytes(b"x")
    d._drop_files({dmp._partial_name(1, "aaaa"), dmp._partial_name(2, "aaaa")})
    assert sorted(os.listdir(st)) == sorted([".lock", ".lock.owner", dmp._partial_name(1, "aaaa"),
                                             dmp._partial_name(2, "aaaa"), "state.json", ".srastream-staging",
                                             "srastream-offline.mkfg"])
    d.lock.release()


def test_fetch_checks_its_lock_before_discarding_the_part_of_a_changed_object(tmp_path, monkeypatch):
    """A fetch whose lock was taken over truncated the .part (now the new holder's) when it found the object
    changed on the server, before any lock check."""
    from srastream import fetch as f

    class Lock:
        token = "1-2-abcd1234"
        lost = None

        def check(self):
            if self.lost:
                raise util.LockLost(self.lost)
    lock = Lock()

    class Downloader:
        def __init__(self, url, part, *a, **kw):
            self.part = part

        def run(self):
            with open(self.part, "r+b") as fh:
                fh.write(b"x" * 100)
            lock.lost = "taken over"
            raise f._ObjectChanged("the object changed on the server")
    monkeypatch.setattr(f, "_Downloader", Downloader)
    final = tmp_path / "SRR1.sra"
    part = tmp_path / "SRR1.sra.part"
    with pytest.raises(util.LockLost):
        f._download("SRR1", {"url": "http://127.0.0.1:9/blob", "size": 1000, "md5": None, "source": "test"},
                    final, part, tmp_path / "SRR1.sra.part.progress.json", 1, 0, 0, lock)
    assert part.read_bytes()[:100] == b"x" * 100  # not truncated


def test_take_over_copy_names_the_file_on_a_write_error(tmp_path):
    """A full file system during the take-over copy used to be reported without a path."""
    import zlib
    from srastream.dump import _check_ranges
    data = os.urandom(5000)
    (tmp_path / "p").write_bytes(data)
    fd = os.open("/dev/full", os.O_WRONLY)  # every write fails with ENOSPC
    try:
        with pytest.raises(OSError) as e:
            _check_ranges(tmp_path / "p", [[5000, zlib.crc32(data)]], copy_to=fd, copy_name=tmp_path / "copy")
    finally:
        os.close(fd)
    assert e.value.errno == errno.ENOSPC and e.value.filename == str(tmp_path / "copy")
    assert util.describe_oserror(e.value).startswith("No space left on device: %s" % (tmp_path / "copy"))
