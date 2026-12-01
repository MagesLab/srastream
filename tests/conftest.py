from __future__ import annotations

import gzip
import os
import shutil
import signal
import subprocess
import sys
import time
import uuid
from pathlib import Path

import pytest

HERE = Path(__file__).parent
sys.path.insert(0, str(HERE))

import synth  # noqa: E402

SRC = HERE.parent / "src"

DUMP_TOOLS = ("vdb-dump", "sra-stat", "fastq-dump", "fasterq-dump", "fg-sra", "pigz")


def missing_tools():
    return [t for t in DUMP_TOOLS + synth.TOOLS if not shutil.which(t)]


def have_dump_tools():
    return not missing_tools()


SKIP_REASON = "MISSING PROGRAMS %s: end-to-end test skipped" % ", ".join(missing_tools())
needs_tools = pytest.mark.skipif(not have_dump_tools(), reason=SKIP_REASON)


# Skipping the end-to-end tests silently would make a run without the tools look like a
# pass: say so at the start and at the end, and fail with SRASTREAM_REQUIRE_TOOLS=1 (CI).
_BANNER = ("!" * 78 + "\n!! sra-tools (with latf-load, fastq-load, kar, vdb-copy), fg-sra and pigz are not all on "
           "PATH.\n!! Missing: %s\n!! ALL END-TO-END TESTS (dump, parity, restarts, kills) ARE SKIPPED; only unit "
           "and fetch\n!! tests run. Install them (see docs/development.md) for a real test run.\n" + "!" * 78)


def pytest_report_header(config):
    if not missing_tools():
        return "srastream: all external programs found (%s)" % ", ".join(DUMP_TOOLS + synth.TOOLS)


def pytest_sessionstart(session):
    if missing_tools():
        if os.environ.get("SRASTREAM_REQUIRE_TOOLS") == "1":
            raise pytest.UsageError("SRASTREAM_REQUIRE_TOOLS=1 but programs are missing on PATH: %s" %
                                    ", ".join(missing_tools()))
        tr = session.config.pluginmanager.get_plugin("terminalreporter")
        if tr is not None:  # also with -q, which hides the report header
            tr.write_line(_BANNER % ", ".join(missing_tools()), red=True, bold=True)


def pytest_terminal_summary(terminalreporter, exitstatus, config):
    if missing_tools():
        n = len(terminalreporter.stats.get("skipped", []))
        terminalreporter.write_line(_BANNER % ", ".join(missing_tools()), red=True, bold=True)
        terminalreporter.write_line("%d tests were skipped." % n, red=True, bold=True)


# --------------------------------------------------------------------------- random kills

def random_kills(args, env, rng, baseline_s, progress, max_runs=80):
    """Run ``args`` again and again, SIGKILLing its process group, until a run completes;
    returns the number of kills. The first two runs are killed a random moment after they
    made progress (``progress()`` changed: a checkpoint was written), so that there are at
    least two kills whatever the speed of the machine; later runs at a random moment
    scaled from the duration of an uninterrupted run (``baseline_s``), widened whenever a
    run was killed before it got anywhere, so that a slow or loaded machine progresses."""
    lo, hi = 0.05 * baseline_s, 0.5 * baseline_s
    kills = 0
    for _ in range(max_runs):
        before = progress()
        proc = subprocess.Popen(args, env=env, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL,
                                start_new_session=True)
        try:
            if kills < 2:
                deadline = time.time() + 30 * baseline_s + 60
                while progress() == before and proc.poll() is None and time.time() < deadline:
                    time.sleep(0.01)
                rc = proc.wait(rng.uniform(0, 0.1 * baseline_s))
            else:
                rc = proc.wait(rng.uniform(lo, hi))
            assert rc == 0
            return kills
        except subprocess.TimeoutExpired:
            os.killpg(proc.pid, signal.SIGKILL)
            proc.wait()
            kills += 1
        if progress() == before:
            lo, hi = lo * 1.5, hi * 1.5
    pytest.fail("never completed in %d runs (last kill window %.1f-%.1f s)" % (max_runs, lo, hi))


# --------------------------------------------------------------------------- descendants

def tag_env(extra=None):
    """(env additions, tag): every process started with them carries the tag in its
    environment, which its children inherit - to find descendants after the parent died."""
    tag = uuid.uuid4().hex
    env = dict(extra or {})
    env["SRASTREAM_TEST_TAG"] = tag
    return env, tag


def tagged_processes(tag):
    """Live (non-zombie) processes whose environment carries ``tag``: (pid, command)."""
    needle = ("SRASTREAM_TEST_TAG=" + tag).encode()
    found = []
    for d in os.listdir("/proc"):
        if not d.isdigit():
            continue
        try:
            with open("/proc/%s/environ" % d, "rb") as f:
                if needle not in f.read().split(b"\0"):
                    continue
            with open("/proc/%s/stat" % d, "rb") as f:
                if f.read().rsplit(b")", 1)[1].split()[0] == b"Z":
                    continue
            with open("/proc/%s/cmdline" % d, "rb") as f:
                found.append((int(d), f.read().replace(b"\0", b" ").decode(errors="replace")[:200]))
        except OSError:
            pass
    return found


def wait_no_tagged_processes(tag, timeout=5.0):
    deadline = time.time() + timeout
    left = tagged_processes(tag)
    while left and time.time() < deadline:
        time.sleep(0.1)
        left = tagged_processes(tag)
    return left


def srastream_env(extra=None):
    env = dict(os.environ)
    env["PYTHONPATH"] = str(SRC) + os.pathsep + env.get("PYTHONPATH", "")
    env.pop("SRASTREAM_TEST_KILL", None)
    for var in ("NO_PROXY", "no_proxy"):  # the fetch tests talk to a local server
        cur = env.get(var, "")
        if "127.0.0.1" not in cur:
            env[var] = "127.0.0.1,localhost" + ("," + cur if cur else "")
    if extra:
        env.update(extra)
    return env


def run_srastream(args, extra_env=None, timeout=600, **kw):
    """Run the CLI in a subprocess; returns CompletedProcess (stdout/stderr text)."""
    return subprocess.run([sys.executable, "-m", "srastream"] + [str(a) for a in args],
                          env=srastream_env(extra_env), stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                          text=True, timeout=timeout, **kw)


def fastq_records(path):
    op = gzip.open if str(path).endswith(".gz") else open
    with op(path, "rb") as f:
        data = f.read()
    lines = data.split(b"\n")
    assert lines[-1] == b"", "file does not end with a newline"
    lines = lines[:-1]
    assert len(lines) % 4 == 0
    return [tuple(lines[i:i + 4]) for i in range(0, len(lines), 4)]


def assert_same_records(ref_path, out_path, bare_plus: bool):
    """Records of out_path equal fasterq-dump's: identical '@' line, sequence and quality;
    the '+' line identical, or bare '+' if bare_plus."""
    ref = fastq_records(ref_path) if ref_path is not None else []
    out = fastq_records(out_path)
    assert len(out) == len(ref), "%s: %d records, fasterq-dump %d" % (out_path, len(out), len(ref))
    for i, (r, o) in enumerate(zip(ref, out)):
        assert o[0] == r[0] and o[1] == r[1] and o[3] == r[3], "record %d differs:\n%r\n%r" % (i, r, o)
        if bare_plus:
            assert o[2] == b"+", o[2]
        else:
            assert o[2] == r[2], (o[2], r[2])


# --------------------------------------------------------------------------- archives

ARCHIVES = {
    # name: (builder, kwargs, description)
    "p2": ("latf", dict(nspots=600), "2 reads 28+150 (10x v3 style)"),
    "single": ("latf", dict(nspots=500, r2len=None), "single-read run (latf: 2nd slot empty, technical)"),
    "orph": ("latf", dict(nspots=500, drop_r1=(3, 50, 499), drop_r2=(5, 51, 500), keep_names=True),
             "2 reads with zero-length reads (orphans), original names"),
    "trim": ("latf", dict(nspots=500, trim_r2=True, keep_names=True), "variable R2 length, names"),
    "t3": ("layout", dict(nspots=500, layout=[(8, "T"), (26, "B"), (91, "B")]), "I1(T)+R1+R2, 8/26/91"),
    "t4": ("layout", dict(nspots=500, layout=[(10, "T"), (10, "T"), (28, "B"), (90, "B")]),
           "I1(T)+I2(T)+R1+R2, 10/10/28/90"),
    "b4": ("layout", dict(nspots=500, layout=[(10, "B"), (10, "B"), (28, "B"), (90, "B")]),
           "4 biological reads 10/10/28/90 (index reads typed biological)"),
    "tb": ("layout", dict(nspots=500, layout=[(28, "T"), (90, "B")]), "barcode read typed technical + R2"),
    "lite": ("layout", dict(nspots=500, layout=[(8, "T"), (28, "B"), (91, "B")], lite=True),
             "SRA-Lite-like (.sralite, qualities synthesised '?')"),
}


@pytest.fixture(scope="session")
def archive_dir(tmp_path_factory):
    return tmp_path_factory.mktemp("archives")


_cache = {}


def get_archive(archive_dir, name):
    if name in _cache:
        return _cache[name]
    kind, kw, _ = ARCHIVES[name] if name in ARCHIVES else EXTRA[name]
    wd = archive_dir / name
    if kind == "latf":
        p = synth.make_latf(wd, name, **kw)
    else:
        p = synth.make_layout(wd, name, **kw)
    ref = synth.reference_dump(p, archive_dir / ("ref_" + name))
    _cache[name] = (p, ref)
    return _cache[name]


EXTRA = {
    # orphans only at the end of a >10k-spot chunk: the plan from the first spots is fg-sra,
    # the full scan says no -> the chunk is redone with fastq-dump
    "late_orphans": ("latf", dict(nspots=12_500, drop_r2=(12_400,), r1len=28, r2len=60), "late orphans"),
    # many chunks for kill tests
    "many": ("latf", dict(nspots=20_000, r1len=28, r2len=90), "20k spots"),
    # two reads of the same length: swapped outputs have the same sizes
    "eq": ("latf", dict(nspots=600, r1len=50, r2len=50), "2 reads 50+50"),
    "eqnames": ("latf", dict(nspots=600, r1len=50, r2len=50, keep_names=True), "2 reads 50+50, names"),
}


@pytest.fixture(scope="session")
def archives(archive_dir):
    if not have_dump_tools():
        pytest.skip("tools missing")
    return lambda name: get_archive(archive_dir, name)
