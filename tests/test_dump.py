"""End-to-end tests of ``srastream dump`` on synthetic archives, against fasterq-dump."""

import fcntl
import json
import os
import shutil
import signal
import subprocess
import sys
import textwrap
import time

import pytest

from conftest import (ARCHIVES, assert_same_records, fastq_records, needs_tools, random_kills, run_srastream,
                      srastream_env, tag_env, tagged_processes, wait_no_tagged_processes)
from srastream.util import host_identity

pytestmark = needs_tools


def dump(sra, staging, outdir, slots, *extra, env=None, check=True):
    args = ["dump", sra, "--workdir", staging, "--threads", "2"]
    for s in slots:
        args += ["--read", "%d=%s" % (s, outdir / ("slot%d.fastq.gz" % s))]
    p = run_srastream(args + list(extra), extra_env=env)
    if check:
        assert p.returncode == 0, p.stderr
    return p


@pytest.mark.parametrize("engine", ["fg-sra", "fastq-dump"])
@pytest.mark.parametrize("name", sorted(ARCHIVES))
def test_parity_with_fasterq_dump(archives, tmp_path, name, engine):
    sra, ref = archives(name)
    slots = sorted(ref)
    out = tmp_path / "out"
    p = dump(sra, tmp_path / "staging", out, slots, "--chunk-spots", "170", "--engine", engine)
    assert not (tmp_path / "staging").exists()
    for s in slots:
        assert_same_records(ref[s], out / ("slot%d.fastq.gz" % s), bare_plus=(engine == "fg-sra"))
    if name in ("orph",):
        assert "zero-length read" in p.stderr
    if name == "b4" and engine == "fg-sra":
        assert "4 biological reads per spot" in p.stderr


def test_subset_of_slots_and_prefetch_dir(archives, tmp_path):
    sra, ref = archives("t4")
    pdir = tmp_path / "prefetch" / "SRR000004"
    pdir.mkdir(parents=True)
    shutil.copy(sra, pdir / "SRR000004.sra")
    out = tmp_path / "out"
    dump(pdir, tmp_path / "st", out, [2, 4])
    assert sorted(os.listdir(out)) == ["slot2.fastq.gz", "slot4.fastq.gz"]
    for s in (2, 4):
        recs = fastq_records(out / ("slot%d.fastq.gz" % s))
        refr = fastq_records(ref[s])
        # the accession in the deflines comes from the file name
        assert [r[0].replace(b"@SRR000004.", b"@t4.") for r in recs] == [r[0] for r in refr]
        assert [r[1:] for r in recs] == [(r[1], b"+", r[3]) for r in refr]


def test_late_orphans_redo_chunk_with_fastq_dump(archives, tmp_path):
    sra, ref = archives("late_orphans")
    out = tmp_path / "out"
    p = dump(sra, tmp_path / "st", out, [1, 2])
    assert "redoing spots 1-12500 with fastq-dump" in p.stderr, p.stderr
    for s in (1, 2):
        assert_same_records(ref[s], out / ("slot%d.fastq.gz" % s), bare_plus=True)


def test_missing_slot_and_empty_slot(archives, tmp_path):
    sra, ref = archives("p2")
    p = dump(sra, tmp_path / "st", tmp_path / "o" / "sub", [1, 3], check=False)
    assert p.returncode == 1 and "slot(s) 3 do not exist" in p.stderr
    # refused before the first checkpoint: nothing it created is left behind
    assert not (tmp_path / "st").exists() and not (tmp_path / "o").exists()
    sra, ref = archives("single")
    p = dump(sra, tmp_path / "st2", tmp_path / "o2", [1, 2])
    assert "slot 2 has no non-empty reads" in p.stderr
    assert fastq_records(tmp_path / "o2" / "slot2.fastq.gz") == []
    assert_same_records(ref[1], tmp_path / "o2" / "slot1.fastq.gz", bare_plus=True)


def test_refuses_foreign_workdir_and_dest_inside(archives, tmp_path):
    sra, _ = archives("p2")
    st = tmp_path / "st"
    st.mkdir()
    (st / "precious.txt").write_text("x")
    p = dump(sra, st, tmp_path / "o", [1], check=False)
    assert p.returncode == 1 and "not a srastream staging directory" in p.stderr
    assert (st / "precious.txt").exists()
    p = dump(sra, tmp_path / "st2", tmp_path / "st2" / "o", [1], check=False)
    assert p.returncode == 2 and "inside --workdir" in p.stderr  # an invalid command line


def test_lock(archives, tmp_path):
    sra, _ = archives("p2")
    st = tmp_path / "st"
    st.mkdir()
    (st / ".srastream-staging").touch()
    fd = os.open(str(st / ".lock"), os.O_RDWR | os.O_CREAT)
    fcntl.flock(fd, fcntl.LOCK_EX)
    try:
        p = dump(sra, st, tmp_path / "o", [1], env={"SRASTREAM_LOCK_WAIT": "1"}, check=False)
        assert p.returncode == 75 and "locked by another" in p.stderr
    finally:
        os.close(fd)


def _outputs(outdir, slots):
    return {s: (outdir / ("slot%d.fastq.gz" % s)).read_bytes() for s in slots}


@pytest.fixture(scope="module")
def many_baseline(archives, tmp_path_factory):
    sra, ref = archives("many")
    d = tmp_path_factory.mktemp("many_base")
    dump(sra, d / "st", d / "out", [1, 2], "--chunk-spots", "1500")
    return sra, ref, _outputs(d / "out", [1, 2])


KILL_POINTS = ["partial_write:3", "partial_write:21", "data_synced:1", "data_synced:5", "state_tmp_written:2",
               "state_tmp_written:4", "checkpoint_written:3", "complete_written:1", "dest_placed:1",
               "cleanup_step:1", "cleanup_step:3", "marker_removed:1"]


@pytest.mark.parametrize("point", KILL_POINTS)
def test_kill_at_point_then_resume(many_baseline, tmp_path, point):
    sra, ref, base = many_baseline
    st, out = tmp_path / "st", tmp_path / "out"
    p = dump(sra, st, out, [1, 2], "--chunk-spots", "1500", env={"SRASTREAM_TEST_KILL": point}, check=False)
    assert p.returncode == -9, (p.returncode, p.stderr[-2000:])
    if point.startswith("marker_removed"):  # STAGING holds only the lock files now (flock and owner file)
        assert sorted(os.listdir(st)) == [".lock", ".lock.owner"]
    p = dump(sra, st, out, [1, 2], "--chunk-spots", "1500")
    if not point.startswith(("dest_placed", "cleanup_step", "marker_removed")):
        assert "resuming from checkpoint" in p.stderr
    assert "fresh copies" not in p.stderr  # flock: the killed run cannot hold it any more
    assert _outputs(out, [1, 2]) == base  # byte-identical to the uninterrupted run
    assert not st.exists()


def test_dest_deleted_after_partial_finalize(many_baseline, tmp_path):
    """The workflow engine deletes DEST of a failed job: a kill after the first DEST was
    placed, followed by deleting it, must still resume and produce it again."""
    sra, ref, base = many_baseline
    st, out = tmp_path / "st", tmp_path / "out"
    p = dump(sra, st, out, [1, 2], "--chunk-spots", "1500", env={"SRASTREAM_TEST_KILL": "dest_placed:1"},
             check=False)
    assert p.returncode == -9
    shutil.rmtree(out)
    dump(sra, st, out, [1, 2], "--chunk-spots", "1500")
    assert _outputs(out, [1, 2]) == base


def test_different_arguments_start_over(many_baseline, tmp_path):
    sra, ref, base = many_baseline
    st, out = tmp_path / "st", tmp_path / "out"
    p = dump(sra, st, out, [1], "--chunk-spots", "1500", env={"SRASTREAM_TEST_KILL": "checkpoint_written:2"},
             check=False)
    assert p.returncode == -9
    p = dump(sra, st, out, [1, 2], "--chunk-spots", "1500")
    assert "discarding it and starting over" in p.stderr and "slots: [1] -> [1, 2]" in p.stderr
    assert _outputs(out, [1, 2]) == base


def test_changed_chunk_size_resumes(many_baseline, tmp_path):
    sra, ref, base = many_baseline
    st, out = tmp_path / "st", tmp_path / "out"
    p = dump(sra, st, out, [1, 2], "--chunk-spots", "1500", env={"SRASTREAM_TEST_KILL": "checkpoint_written:2"},
             check=False)
    assert p.returncode == -9
    p = dump(sra, st, out, [1, 2], "--chunk-spots", "7000")
    assert "resuming from checkpoint" in p.stderr
    for s in (1, 2):
        assert_same_records(ref[s], out / ("slot%d.fastq.gz" % s), bare_plus=True)


def test_sigterm_is_resumable(many_baseline, tmp_path):
    sra, ref, base = many_baseline
    st, out = tmp_path / "st", tmp_path / "out"
    args = [sys.executable, "-m", "srastream", "dump", str(sra), "--workdir", str(st), "--chunk-spots", "1500",
            "--read", "1=%s" % (out / "slot1.fastq.gz"), "--read", "2=%s" % (out / "slot2.fastq.gz")]
    proc = subprocess.Popen(args, env=srastream_env(), stderr=subprocess.PIPE, text=True)
    deadline = time.time() + 60
    while time.time() < deadline and not (st / "state.json").exists():
        time.sleep(0.05)
    time.sleep(0.3)
    proc.send_signal(signal.SIGTERM)
    err = proc.communicate(timeout=60)[1]
    if proc.returncode == 0:
        pytest.skip("finished before SIGTERM")
    assert proc.returncode == 128 + signal.SIGTERM, err
    assert "rerun the same command to resume" in err
    dump(sra, st, out, [1, 2], "--chunk-spots", "1500")
    assert _outputs(out, [1, 2]) == base


@pytest.mark.slow
@pytest.mark.parametrize("engine,seed", [("fg-sra", 0), ("fg-sra", 1), ("fg-sra", 2), ("fastq-dump", 3)])
def test_random_sigkill_of_process_group(archives, tmp_path, engine, seed):
    """SIGKILL the whole process group (as a batch scheduler does) at random moments, rerun until it
    completes; the result must equal an uninterrupted run byte for byte, and no process may survive."""
    import random
    sra, ref = archives("many")
    rng = random.Random(seed)
    base_dir = tmp_path / "base"
    t0 = time.time()
    dump(sra, base_dir / "st", base_dir / "out", [1, 2], "--chunk-spots", "1500", "--engine", engine)
    baseline = time.time() - t0
    base = _outputs(base_dir / "out", [1, 2])
    st, out = tmp_path / "st", tmp_path / "out"
    args = [sys.executable, "-m", "srastream", "dump", str(sra), "--workdir", str(st), "--chunk-spots", "1500",
            "--engine", engine, "--threads", "2",
            "--read", "1=%s" % (out / "slot1.fastq.gz"), "--read", "2=%s" % (out / "slot2.fastq.gz")]

    def progress():
        try:
            return json.loads((st / "state.json").read_text())["next_spot"]
        except (OSError, ValueError, KeyError):
            return None
    extra, tag = tag_env()
    kills = random_kills(args, srastream_env(extra), rng, baseline, progress)
    print("random SIGKILL test: %d kills before completion (baseline %.1f s)" % (kills, baseline))
    assert kills >= 2, "kills did not interrupt the run"
    assert _outputs(out, [1, 2]) == base
    assert not st.exists()
    assert wait_no_tagged_processes(tag) == []


def test_dump_never_touches_the_network(archives, tmp_path):
    """sra-tools probe cloud metadata services (through any configured proxy) even for local files;
    dump must run them with remote access and cloud detection disabled."""
    import socket
    import threading
    sra, ref = archives("t3")
    lsock = socket.socket()
    lsock.bind(("127.0.0.1", 0))
    lsock.listen(16)
    lsock.settimeout(0.2)
    hits = []
    stop = threading.Event()

    def accept():
        while not stop.is_set():
            try:
                c, _ = lsock.accept()
                hits.append(c.recv(200))
                c.close()
            except OSError:
                pass
    th = threading.Thread(target=accept, daemon=True)
    th.start()
    proxy = "http://127.0.0.1:%d" % lsock.getsockname()[1]
    penv = {k: proxy for k in ("http_proxy", "https_proxy", "HTTP_PROXY", "HTTPS_PROXY", "all_proxy")}
    penv.update({"NO_PROXY": "", "no_proxy": ""})
    try:
        env = srastream_env(penv)
        env.pop("NCBI_SETTINGS", None)
        subprocess.run(["vdb-dump", "--id_range", str(sra)], env=env, stdout=subprocess.DEVNULL,
                       stderr=subprocess.DEVNULL, timeout=120)
        if not hits:
            pytest.skip("sra-tools did not use the fake proxy here; cannot observe network access")
        hits.clear()
        dump(sra, tmp_path / "st", tmp_path / "o", [1, 2, 3], "--chunk-spots", "200", env=penv)
        dump(sra, tmp_path / "st2", tmp_path / "o2", [3], "--engine", "fastq-dump", env=penv)
        assert hits == [], hits
    finally:
        stop.set()
        th.join()
        lsock.close()


# --------------------------------------------------------------------------- v0.2.0 regressions


FAKE_FGSRA = """#!{python}
# fg-sra wrapper for tests: {what}
import os, shutil, sys
args = sys.argv[1:]
mode = {mode!r}
if mode == "swap":
    i, j = args.index("-1"), args.index("-2")
    args[i + 1], args[j + 1] = args[j + 1], args[i + 1]
os.execv({real!r}, [{real!r}] + args)
"""


def _fake_fgsra(tmp_path, mode):
    d = tmp_path / "fakebin"
    d.mkdir(exist_ok=True)
    f = d / "fg-sra"
    f.write_text(FAKE_FGSRA.format(python=sys.executable, what=mode, mode=mode, real=shutil.which("fg-sra")))
    f.chmod(0o755)
    return {"PATH": "%s:%s" % (d, os.environ["PATH"])}


@pytest.mark.parametrize("name,slots", [("p2", [1, 2]), ("eq", [1, 2]), ("eqnames", [1, 2]), ("eq", [1]),
                                        ("p2", [2])])
def test_swapped_fgsra_outputs_are_caught(archives, tmp_path, name, slots):
    """An fg-sra that swaps its -1/-2 outputs used to pass the per-chunk checks (per-slot counts were taken from
    the layout scan). Now every chunk is redone with fastq-dump and the output is right."""
    sra, ref = archives(name)
    out = tmp_path / "out"
    p = dump(sra, tmp_path / "st", out, slots, "--chunk-spots", "250", env=_fake_fgsra(tmp_path, "swap"))
    assert p.stderr.count("with fastq-dump") >= 3, p.stderr
    assert "fastq-dump 3" in p.stderr
    for s in slots:
        assert_same_records(ref[s], out / ("slot%d.fastq.gz" % s), bare_plus=True)


def test_genuine_fgsra_passes_the_per_slot_checks(archives, tmp_path):
    for name, slots in (("eqnames", [1, 2]), ("t4", [1, 2, 3, 4]), ("tb", [1, 2]), ("lite", [1, 2, 3])):
        sra, ref = archives(name)
        out = tmp_path / name
        p = dump(sra, tmp_path / ("st" + name), out, slots, "--chunk-spots", "170")
        assert "redoing" not in p.stderr and "fastq-dump 0" in p.stderr, p.stderr
        for s in slots:
            assert_same_records(ref[s], out / ("slot%d.fastq.gz" % s), bare_plus=True)


def test_symlinked_archive_takes_the_link_name(archives, tmp_path):
    sra, ref = archives("p2")
    link = tmp_path / "SRR777.sra"
    link.symlink_to(sra)
    out = tmp_path / "out"
    dump(link, tmp_path / "st", out, [1], "--chunk-spots", "250")
    recs = fastq_records(out / "slot1.fastq.gz")
    assert recs[0][0].startswith(b"@SRR777.1 ")
    assert [r[0].replace(b"@SRR777.", b"@p2.") for r in recs] == [r[0] for r in fastq_records(ref[1])]
    # resume through the link keeps the accession
    st = tmp_path / "st2"
    p = dump(link, st, tmp_path / "o2", [1], "--chunk-spots", "250", env={"SRASTREAM_TEST_KILL": "checkpoint_written:1"},
             check=False)
    assert p.returncode == -9
    p = dump(link, st, tmp_path / "o2", [1], "--chunk-spots", "250")
    assert "resuming from checkpoint" in p.stderr
    assert (tmp_path / "o2" / "slot1.fastq.gz").read_bytes() == (out / "slot1.fastq.gz").read_bytes()
    p = run_srastream(["info", link, "--spots", "10"])
    assert json.loads(p.stdout)["accession"] == "SRR777"


def test_lock_fallback_without_flock(archives, tmp_path):
    sra, ref = archives("p2")
    env = {"SRASTREAM_TEST_FLOCK_ERRNO": "ENOLCK", "SRASTREAM_LOCK_WAIT": "1"}
    st = tmp_path / "st"
    # a stale lock file of a process that is gone (same host)
    st.mkdir()
    (st / ".srastream-staging").touch()
    dead = subprocess.Popen(["true"])
    dead.wait()
    (st / ".lock.owner").write_text(json.dumps(dict(host_identity(), pid=dead.pid, start=None, token="x")))
    p = dump(sra, st, tmp_path / "o", [1, 2], env=env)
    assert "flock) does not work" in p.stderr and "removed stale lock file" in p.stderr
    assert not st.exists()
    assert_same_records(ref[2], tmp_path / "o" / "slot2.fastq.gz", bare_plus=True)
    # a live holder on this host
    st.mkdir()
    (st / ".srastream-staging").touch()
    (st / ".lock.owner").write_text(json.dumps(dict(host_identity(), pid=os.getpid(), start=None, token="y")))
    p = dump(sra, st, tmp_path / "o", [1, 2], env=env, check=False)
    assert p.returncode == 75 and "locked by another srastream process (pid %d" % os.getpid() in p.stderr


def test_lock_error_other_than_contention(archives, tmp_path):
    sra, _ = archives("p2")
    p = dump(sra, tmp_path / "st", tmp_path / "o", [1], env={"SRASTREAM_TEST_FLOCK_ERRNO": "EIO"}, check=False)
    assert p.returncode == 1 and "cannot lock" in p.stderr and "locked by another" not in p.stderr


def test_bad_dest_fails_up_front(archives, tmp_path):
    sra, _ = archives("p2")
    (tmp_path / "isdir").mkdir()
    (tmp_path / "afile").write_text("x")
    for dest, msg in ((tmp_path / "isdir", "DEST is a directory"),
                      (tmp_path / "afile" / "R1.fastq.gz", "afile is not a directory")):
        p = run_srastream(["dump", sra, "--workdir", tmp_path / "st", "--read", "1=%s" % dest])
        assert p.returncode == 1 and msg in p.stderr and "Traceback" not in p.stderr, p.stderr
        assert len(p.stderr.strip().splitlines()) == 1
        assert not (tmp_path / "st").exists()  # before any work


def test_cross_filesystem_resume_does_not_copy_placed_dests_again(many_baseline, tmp_path):
    sra, ref, base = many_baseline
    st, out = tmp_path / "st", tmp_path / "out"
    env = {"SRASTREAM_TEST_NO_HARDLINK": "1"}
    p = dump(sra, st, out, [1, 2], "--chunk-spots", "1500", env=dict(env, SRASTREAM_TEST_KILL="dest_placed:2"),
             check=False)
    assert p.returncode == -9
    ino = (out / "slot1.fastq.gz").stat().st_ino
    p = dump(sra, st, out, [1, 2], "--chunk-spots", "1500", env=env)
    assert "slot 1: %s already in place" % (out / "slot1.fastq.gz") in p.stderr, p.stderr
    assert p.stderr.count("different file system") == 1  # only slot 2 copied
    assert (out / "slot1.fastq.gz").stat().st_ino == ino
    assert _outputs(out, [1, 2]) == base


def test_failed_verification_discards_progress(many_baseline, tmp_path):
    """A verification failure used to repeat on every rerun (the checkpoint covers the whole archive)."""
    sra, ref, base = many_baseline
    st, out = tmp_path / "st", tmp_path / "out"
    p = dump(sra, st, out, [1, 2], "--chunk-spots", "1500", env={"SRASTREAM_TEST_KILL": "checkpoint_written:14"},
             check=False)
    assert p.returncode == -9
    state = json.loads((st / "state.json").read_text())
    assert state["next_spot"] == 20001 and not state["complete"]
    state["written"]["2"]["bases"] += 1  # e.g. an output that does not add up
    (st / "state.json").write_text(json.dumps(state))
    p = dump(sra, st, out, [1, 2], "--chunk-spots", "1500", check=False)
    assert p.returncode == 1 and "verification failed" in p.stderr and "rerun converts from scratch" in p.stderr
    assert (tmp_path / "st.failed-state.json").exists()
    assert not (st / "state.json").exists() and not (out / "slot1.fastq.gz").exists()
    p = dump(sra, st, out, [1, 2], "--chunk-spots", "1500")
    assert _outputs(out, [1, 2]) == base


@pytest.mark.parametrize("point", ["checkpoint_written:3", "complete_written:1"])
def test_truncated_partial_starts_over(many_baseline, tmp_path, point):
    sra, ref, base = many_baseline
    st, out = tmp_path / "st", tmp_path / "out"
    p = dump(sra, st, out, [1, 2], "--chunk-spots", "1500", env={"SRASTREAM_TEST_KILL": point}, check=False)
    assert p.returncode == -9
    (part,) = st.glob("slot_2.*.fastq.gz.partial")
    os.truncate(str(part), part.stat().st_size - 100)
    p = dump(sra, st, out, [1, 2], "--chunk-spots", "1500")
    assert "shorter than its checkpoint" in p.stderr and "starting over" in p.stderr
    assert _outputs(out, [1, 2]) == base


# a driver like bioconda's sratools that forks the real program and then keeps the child
# alive (the real program stays in the middle of its work): any survivor would show
SLOW_DRIVER = """#!/bin/sh
case "$*" in
  *READ_LEN,READ_TYPE*) ( "{real}" "$@"; exec sleep 300 ) & wait ;;
  *) exec "{real}" "$@" ;;
esac
"""


def _slow_driver_env(tmp_path, tool):
    d = tmp_path / "slowbin"
    d.mkdir(exist_ok=True)
    f = d / tool
    f.write_text(SLOW_DRIVER.format(real=shutil.which(tool)))
    f.chmod(0o755)
    return {"PATH": "%s:%s" % (d, os.environ["PATH"])}


@pytest.mark.parametrize("sig", ["KILL", "TERM"])
@pytest.mark.parametrize("engine,point", [("fg-sra", "engine_started:1"), ("fastq-dump", "engine_started:1"),
                                          ("fg-sra", "partial_write:3"), ("fastq-dump", "partial_write:3"),
                                          ("fg-sra", "scan_reading:2"), ("fg-sra", "slow-scan")])
def test_no_process_survives_a_kill(many_baseline, tmp_path, engine, point, sig):
    """SIGKILL or SIGTERM of srastream at engine start, in the middle of a chunk and during a
    layout scan: no descendant may survive - in particular not the vdb-dump-orig/fastq-dump-orig
    that bioconda's sratools driver forks without passing signals on. SIGTERM must end the run
    promptly; the rerun completes."""
    sra, ref, base = many_baseline
    st, out = tmp_path / "st", tmp_path / "out"
    env, tag = tag_env()
    if point == "slow-scan":
        env.update(_slow_driver_env(tmp_path, "vdb-dump"))
        point = "scan_reading:1"
    env["SRASTREAM_TEST_KILL"] = "%s:%s" % (point, sig)
    t0 = time.time()
    p = dump(sra, st, out, [1, 2], "--chunk-spots", "1500", "--engine", engine, env=env, check=False)
    assert time.time() - t0 < 60
    assert p.returncode == (-9 if sig == "KILL" else 128 + signal.SIGTERM), (p.returncode, p.stderr[-2000:])
    assert "TEST: SIG%s at %s" % (sig, point.split(":")[0]) in p.stderr, p.stderr[-2000:]
    left = wait_no_tagged_processes(tag)
    assert left == [], "processes survived srastream: %s" % left
    dump(sra, st, out, [1, 2], "--chunk-spots", "1500", "--engine", engine)
    for s in (1, 2):
        assert_same_records(ref[s], out / ("slot%d.fastq.gz" % s), bare_plus=(engine == "fg-sra"))


@pytest.mark.parametrize("engine", ["fg-sra", "fastq-dump"])
def test_write_error_fails_promptly(many_baseline, tmp_path, engine):
    """A failed write of a partial file (ENOSPC, EDQUOT, EIO) used to hang the fastq-dump
    engine (and every fallback chunk): pigz's drain died, the relay blocked on pigz's stdin,
    fastq-dump on the FIFO. It must fail at once, leave no process behind, and the rerun
    (once there is space again) must complete."""
    sra, ref, base = many_baseline
    st, out = tmp_path / "st", tmp_path / "out"
    env, tag = tag_env({"SRASTREAM_TEST_FAIL": "partial_write:3:ENOSPC"})
    t0 = time.time()
    p = dump(sra, st, out, [1, 2], "--chunk-spots", "1500", "--engine", engine, env=env, check=False)
    assert time.time() - t0 < 60
    assert p.returncode == 1 and "No space left on device" in p.stderr, p.stderr[-2000:]
    assert "Traceback" not in p.stderr
    assert wait_no_tagged_processes(tag) == []
    dump(sra, st, out, [1, 2], "--chunk-spots", "1500", "--engine", engine)
    for s in (1, 2):
        assert_same_records(ref[s], out / ("slot%d.fastq.gz" % s), bare_plus=(engine == "fg-sra"))


@pytest.fixture
def tiny_fs(tmp_path):
    mnt = tmp_path / "tiny"
    mnt.mkdir()
    p = subprocess.run(["mount", "-t", "tmpfs", "-o", "size=600k", "tmpfs", str(mnt)], stdout=subprocess.PIPE,
                       stderr=subprocess.STDOUT, text=True)
    if p.returncode != 0:
        pytest.skip("cannot mount a small tmpfs here (needs root): %s; the injected write error test covers the "
                    "same path" % p.stdout.strip())
    yield mnt
    subprocess.run(["umount", "-l", str(mnt)])


@pytest.mark.parametrize("engine", ["fg-sra", "fastq-dump"])
def test_full_file_system_fails_promptly(many_baseline, tiny_fs, tmp_path, engine):
    sra, ref, base = many_baseline
    env, tag = tag_env()
    t0 = time.time()
    p = dump(sra, tiny_fs / "st", tmp_path / "out", [1, 2], "--chunk-spots", "20000", "--engine", engine, env=env,
             check=False)
    assert time.time() - t0 < 60
    assert p.returncode == 1 and "No space left on device" in p.stderr, p.stderr[-2000:]
    assert wait_no_tagged_processes(tag) == []


def test_children_die_with_a_sigkilled_parent_started_while_threads_run(tmp_path):
    script = textwrap.dedent("""
        import sys, threading, time
        from srastream.util import popen
        stop = threading.Event()
        ts = [threading.Thread(target=lambda: [time.sleep(0.001) for _ in iter(stop.is_set, True)], daemon=True)
              for _ in range(4)]
        [t.start() for t in ts]
        procs = [popen(["sleep", "300"]) for _ in range(20)]
        print(" ".join(str(p.pid) for p in procs), flush=True)
        time.sleep(300)
    """)
    extra, tag = tag_env()
    p = subprocess.Popen([sys.executable, "-c", script], env=srastream_env(extra), stdout=subprocess.PIPE, text=True)
    sups = [int(x) for x in p.stdout.readline().split()]
    assert len(sups) == 20
    # every supervisor got to start its program (not stuck in the child before exec)
    deadline = time.time() + 20
    while time.time() < deadline:
        sleeps = [pid for pid, cmd in tagged_processes(tag) if cmd.startswith("sleep 300")]
        if len(sleeps) == 20:
            break
        time.sleep(0.05)
    else:
        pytest.fail("only %d of 20 children started" % len(sleeps))
    p.send_signal(signal.SIGKILL)
    p.wait()
    assert wait_no_tagged_processes(tag) == []


# --------------------------------------------------------------------------- v0.3.0 regressions

def test_staging_with_only_lock_files_is_accepted(archives, tmp_path):
    """A run killed between removing the marker and the lock left STAGING with only the lock
    file(s): every rerun used to refuse it as a foreign directory."""
    sra, ref = archives("p2")
    st = tmp_path / "st"
    st.mkdir()
    (st / ".lock").touch()
    (st / ".lock.owner").write_text("{}")
    os.utime(st / ".lock.owner", (0, 0))
    dump(sra, st, tmp_path / "o", [1, 2], env={"SRASTREAM_TEST_FLOCK_ERRNO": "ENOLCK",
                                               "SRASTREAM_LOCK_HEARTBEAT": "0.3"})
    assert_same_records(ref[2], tmp_path / "o" / "slot2.fastq.gz", bare_plus=True)
    assert not st.exists()
    st.mkdir()
    (st / ".lock").touch()  # flock works: only the lock file
    dump(sra, st, tmp_path / "o", [1, 2])
    assert not st.exists()


def test_dest_checks_use_real_paths(archives, tmp_path):
    sra, _ = archives("p2")
    (tmp_path / "o").mkdir()
    p = run_srastream(["dump", sra, "--workdir", tmp_path / "st", "--read", "1=%s/o/x.fq.gz" % tmp_path,
                       "--read", "2=%s/o/sub/../x.fq.gz" % tmp_path])
    assert p.returncode == 2 and "slots 1 and 2 have the same DEST" in p.stderr  # invalid command line
    p = run_srastream(["dump", sra, "--workdir", tmp_path / "st", "--read", "1=%s" % sra])
    assert p.returncode == 2 and "DEST is the input archive" in p.stderr
    (tmp_path / "stlink").symlink_to(tmp_path / "st2", target_is_directory=True)
    p = run_srastream(["dump", sra, "--workdir", tmp_path / "st2", "--read", "1=%s/stlink/x.fq.gz" % tmp_path])
    assert p.returncode == 2 and "DEST is inside --workdir" in p.stderr
    assert not (tmp_path / "st").exists() and not (tmp_path / "st2").exists()


def test_missing_programs_listed_before_anything_is_created(archives, tmp_path):
    sra, _ = archives("p2")
    d = tmp_path / "bin"
    d.mkdir()
    (d / "vdb-dump").symlink_to(shutil.which("vdb-dump"))
    p = run_srastream(["dump", sra, "--workdir", tmp_path / "st", "--read", "1=%s/o/x.fq.gz" % tmp_path],
                      extra_env={"PATH": str(d)})
    assert p.returncode == 1 and "required programs not found on PATH: sra-stat, fastq-dump, fg-sra" in p.stderr
    assert "mamba install" in p.stderr and "--engine fastq-dump" in p.stderr
    assert not (tmp_path / "st").exists() and not (tmp_path / "o").exists()


def test_info_reports_missing_programs(archives, tmp_path):
    sra, _ = archives("p2")
    d = tmp_path / "bin"
    d.mkdir()
    p = run_srastream(["info", sra], extra_env={"PATH": str(d)})
    assert p.returncode == 1 and "required programs not found on PATH: vdb-dump, sra-stat" in p.stderr, p.stderr
    assert "mamba install" in p.stderr and "Traceback" not in p.stderr


def test_failed_cross_filesystem_hand_over_leaves_no_temporary_file(many_baseline, tmp_path):
    """A copy that fails (e.g. a full file system at DEST) used to leave the hidden
    temporary file next to DEST until the next run."""
    sra, ref, base = many_baseline
    st, out = tmp_path / "st", tmp_path / "out"
    env = {"SRASTREAM_TEST_NO_HARDLINK": "1"}
    p = dump(sra, st, out, [1, 2], "--chunk-spots", "1500", env=dict(env, SRASTREAM_TEST_FAIL="copy_write:1:ENOSPC"),
             check=False)
    tmp = out / ".slot1.fastq.gz.srastream-tmp"
    assert p.returncode == 1 and "No space left on device: %s" % tmp in p.stderr, p.stderr[-2000:]
    assert "rerun to retry the hand-over" in p.stderr and "Traceback" not in p.stderr
    assert not tmp.exists() and sorted(os.listdir(out)) == []
    dump(sra, st, out, [1, 2], "--chunk-spots", "1500", env=env)
    assert _outputs(out, [1, 2]) == base and not st.exists()


def _kill_at_checkpoint(sra, st, out, n):
    p = dump(sra, st, out, [1, 2], "--chunk-spots", "1500", env={"SRASTREAM_TEST_KILL": "checkpoint_written:%d" % n},
             check=False)
    assert p.returncode == -9


def test_metadata_mismatch_fails_fast_and_can_be_accepted(many_baseline, tmp_path):
    """The archive's stored base count disagrees with its reads: deterministic, so the
    output is kept, a rerun fails again in seconds (not after converting for hours), and
    --accept-metadata-mismatch places it."""
    sra, ref, base = many_baseline
    st, out = tmp_path / "st", tmp_path / "out"
    _kill_at_checkpoint(sra, st, out, 14)
    state = json.loads((st / "state.json").read_text())
    assert state["next_spot"] == 20001 and state["archive"]["stored"]["base_count"]
    state["archive"]["stored"]["base_count"] += 7  # as if the archive's metadata were wrong
    (st / "state.json").write_text(json.dumps(state))
    for _ in range(2):
        t0 = time.time()
        p = dump(sra, st, out, [1, 2], "--chunk-spots", "1500", check=False)
        assert p.returncode == 1 and "archive metadata says" in p.stderr and "--accept-metadata-mismatch" in p.stderr
        assert time.time() - t0 < 30 and (st / "state.json").exists() and not (out / "slot1.fastq.gz").exists()
    p = dump(sra, st, out, [1, 2], "--chunk-spots", "1500", "--accept-metadata-mismatch")
    assert "accepted (--accept-metadata-mismatch)" in p.stderr
    assert _outputs(out, [1, 2]) == base and not st.exists()


def test_repeated_identical_verification_failure_stops_at_once(many_baseline, tmp_path):
    sra, ref, base = many_baseline
    st, out = tmp_path / "st", tmp_path / "out"
    _kill_at_checkpoint(sra, st, out, 1)
    params = json.loads((st / "state.json").read_text())["params"]
    rec = tmp_path / "st.failed-state.json"
    fail = {"time": "x", "problems": ["slot 2: wrote 1 records / 2 bases, archive has 3 / 4"]}
    rec.write_text(json.dumps({"params": params, "failures": [fail]}))
    # one earlier failure: converting again is worth a try
    p = dump(sra, st, out, [1, 2], "--chunk-spots", "1500", env={"SRASTREAM_TEST_KILL": "checkpoint_written:1"},
             check=False)
    assert p.returncode == -9 and "failed before" in p.stderr
    # the same failure twice: stop before converting
    rec.write_text(json.dumps({"params": params, "failures": [fail, fail]}))
    t0 = time.time()
    p = dump(sra, st, out, [1, 2], "--chunk-spots", "1500", check=False)
    assert p.returncode == 1 and "failed 2 times with the same problems" in p.stderr and str(rec) in p.stderr
    assert time.time() - t0 < 30
    # for another input (here: other slots) the record does not count; a success removes it
    rec.unlink()
    rec.write_text(json.dumps({"params": dict(params, slots=[1]), "failures": [fail, fail]}))
    dump(sra, st, out, [1, 2], "--chunk-spots", "1500")
    assert _outputs(out, [1, 2]) == base
    rec.write_text(json.dumps({"params": params, "failures": [fail]}))
    dump(sra, tmp_path / "st", tmp_path / "out2", [1, 2], "--chunk-spots", "1500")
    assert not rec.exists()


def test_failed_verification_twice_tells_that_the_next_run_stops(many_baseline, tmp_path):
    sra, ref, base = many_baseline
    st, out = tmp_path / "st", tmp_path / "out"
    for attempt in range(2):
        _kill_at_checkpoint(sra, st, out, 14)
        state = json.loads((st / "state.json").read_text())
        state["written"]["2"]["bases"] += 1
        (st / "state.json").write_text(json.dumps(state))
        p = dump(sra, st, out, [1, 2], "--chunk-spots", "1500", check=False)
        assert p.returncode == 1 and "verification failed" in p.stderr
        assert ("a rerun converts from scratch" in p.stderr) == (attempt == 0)
        assert ("a rerun stops at once" in p.stderr) == (attempt == 1)
    p = dump(sra, st, out, [1, 2], "--chunk-spots", "1500", check=False)
    assert p.returncode == 1 and "failed 2 times" in p.stderr


def test_require_in_step(archives, tmp_path):
    sra, ref = archives("orph")
    p = dump(sra, tmp_path / "st", tmp_path / "o", [1, 2], "--require-in-step", check=False)
    assert p.returncode == 1 and "--require-in-step" in p.stderr and "zero-length reads" in p.stderr
    assert not (tmp_path / "o" / "slot1.fastq.gz").exists()
    sra, ref = archives("p2")
    dump(sra, tmp_path / "st2", tmp_path / "o2", [1, 2], "--require-in-step")
    sra, ref = archives("single")
    p = dump(sra, tmp_path / "st3", tmp_path / "o3", [1, 2], "--require-in-step", check=False)
    assert p.returncode == 1 and "slot 2 has" in p.stderr


def test_lock_fallback_retry_after_a_kill_on_another_host(archives, tmp_path):
    """Host A was SIGKILLed a moment ago (its lock file is fresh); the retry on host B waits
    until the file is evidently stale instead of failing for the next 10 minutes."""
    sra, ref = archives("p2")
    st = tmp_path / "st"
    st.mkdir()
    (st / ".srastream-staging").touch()
    (st / ".lock.owner").write_text(json.dumps({"pid": 4242, "host": "nodeA", "start": 1, "token": "a"}))
    env = {"SRASTREAM_TEST_FLOCK_ERRNO": "ENOLCK", "SRASTREAM_LOCK_WAIT": "1", "SRASTREAM_LOCK_STALE": "4",
           "SRASTREAM_LOCK_HEARTBEAT": "0.5"}
    t0 = time.time()
    p = dump(sra, st, tmp_path / "o", [1, 2], env=env)
    assert time.time() - t0 >= 4 and "removed stale lock file" in p.stderr and "host nodeA" in p.stderr
    assert_same_records(ref[2], tmp_path / "o" / "slot2.fastq.gz", bare_plus=True)


def test_lock_fallback_take_over_stops_the_holder(many_baseline, tmp_path):
    sra, ref, base = many_baseline
    st, out = tmp_path / "st", tmp_path / "out"
    env, tag = tag_env({"SRASTREAM_TEST_FLOCK_ERRNO": "ENOLCK", "SRASTREAM_LOCK_HEARTBEAT": "0.2"})
    args = [sys.executable, "-m", "srastream", "dump", str(sra), "--workdir", str(st), "--chunk-spots", "500",
            "--engine", "fastq-dump", "--read", "1=%s" % (out / "slot1.fastq.gz")]
    proc = subprocess.Popen(args, env=srastream_env(env), stderr=subprocess.PIPE, text=True)
    deadline = time.time() + 60
    while time.time() < deadline and not (st / "state.json").exists():
        time.sleep(0.05)
    owner = st / ".lock.owner"
    other = json.dumps({"pid": 99, "host": "nodeB", "start": 1, "token": "b"})
    tmp = st / "x"
    tmp.write_text(other)
    os.replace(str(tmp), str(owner))  # another process broke the lock (wrongly) and holds it now
    err = proc.communicate(timeout=60)[1]
    if proc.returncode == 0:
        pytest.skip("finished before the take-over")
    assert proc.returncode == 75, err[-2000:]
    assert "lost the lock" in err and "taken over by pid 99 on host nodeB" in err
    assert owner.read_text() == other  # the new holder's file is left alone
    assert wait_no_tagged_processes(tag) == []


# --------------------------------------------------------------------------- take-over, checksums, exit statuses

def _state(st):
    try:
        return json.loads((st / "state.json").read_text())
    except (OSError, ValueError):
        return None


def _wait_for(cond, timeout, what):
    deadline = time.time() + timeout
    while time.time() < deadline:
        if cond():
            return
        time.sleep(0.02)
    pytest.fail("timed out waiting for %s" % what)


def _stopped(pid):
    with open("/proc/%d/stat" % pid) as f:
        return f.read().rsplit(")", 1)[1].split()[0] == "T"


FALLBACK_LOCK = {"SRASTREAM_TEST_FLOCK_ERRNO": "ENOLCK", "SRASTREAM_LOCK_HEARTBEAT": "0.2", "SRASTREAM_LOCK_STALE": "2",
                 "SRASTREAM_LOCK_WAIT": "1"}


def _dump_args(sra, st, out, slots, *extra):
    args = [sys.executable, "-m", "srastream", "dump", str(sra), "--workdir", str(st), "--threads", "2"]
    for s in slots:
        args += ["--read", "%d=%s" % (s, out / ("slot%d.fastq.gz" % s))]
    return args + list(extra)


@pytest.mark.parametrize("engine", ["fg-sra", "fastq-dump"])
def test_lock_take_over_fences_the_old_holder(archives, tmp_path, engine):
    """Fallback lock. Holder A is suspended in the middle of a chunk; B (another host, another chunk size)
    takes the lock over once A's lock file is stale and continues; then A wakes up and goes on writing until
    it notices. A's late writes used to land in the partial files B continued, and B exited 0 with corrupt
    DESTs. Now B continues in copies of them, A's writes go to files nobody uses, and A exits with 75."""
    sra, ref = archives("many")
    st, out = tmp_path / "st", tmp_path / "out"
    envA, tag = tag_env(dict(FALLBACK_LOCK, SRASTREAM_TEST_KILL="partial_write:6:STOP"))
    A = subprocess.Popen(_dump_args(sra, st, out, [1, 2], "--chunk-spots", "4000", "--engine", engine),
                         env=srastream_env(envA), stderr=subprocess.PIPE, text=True)
    B = None
    try:
        _wait_for(lambda: A.poll() is not None or _stopped(A.pid), 120, "A to stop itself")
        assert A.poll() is None, A.stderr.read()[-2000:]
        a = _state(st)
        envB = dict(FALLBACK_LOCK, SRASTREAM_TEST_HOSTNAME="nodeB", SRASTREAM_TEST_TAG=tag)
        B = subprocess.Popen(_dump_args(sra, st, out, [1, 2], "--chunk-spots", "1500", "--engine", engine),
                             env=srastream_env(envB), stderr=subprocess.PIPE, text=True)

        def b_continued():
            s = _state(st)
            return B.poll() is not None or (s is not None and s["generation"] != a["generation"] and
                                            s["chunks"] > a["chunks"])
        _wait_for(b_continued, 120, "B to take over and write a checkpoint")
        A.send_signal(signal.SIGCONT)  # A's relays go on writing into the files they have open
        errA = A.communicate(timeout=60)[1]
        errB = B.communicate(timeout=120)[1]
    finally:
        for p in (A, B):
            if p is not None and p.poll() is None:
                p.send_signal(signal.SIGCONT)
                p.kill()
                p.wait()
    assert A.returncode == 75 and "lost the lock" in errA, errA[-3000:]
    assert B.returncode == 0, errB[-3000:]
    assert "removed stale lock file" in errB and "continuing in fresh copies of the partial files" in errB
    for s in (1, 2):
        assert_same_records(ref[s], out / ("slot%d.fastq.gz" % s), bare_plus=(engine == "fg-sra"))
    assert not st.exists()
    assert wait_no_tagged_processes(tag) == []


def test_resume_elsewhere_copies_only_when_the_holder_may_still_run(many_baseline, tmp_path):
    """Fallback lock, runs on three hosts. A run stopped by SIGTERM (a job's time limit) releases STAGING: the
    rerun on another host continues in the same files. A run killed by SIGKILL there may still be running as far
    as the next host can tell: that one continues in checked copies. The output is the same as without them."""
    sra, ref, base = many_baseline
    st, out = tmp_path / "st", tmp_path / "out"
    p = dump(sra, st, out, [1, 2], "--chunk-spots", "1500", check=False, env=dict(
        FALLBACK_LOCK, SRASTREAM_TEST_HOSTNAME="nodeA", SRASTREAM_TEST_KILL="checkpoint_written:2:TERM"))
    assert p.returncode == 128 + signal.SIGTERM, p.stderr[-2000:]
    assert _state(st)["holder"]["released"] and not (st / ".lock.owner").exists()
    p = dump(sra, st, out, [1, 2], "--chunk-spots", "1500", check=False, env=dict(
        FALLBACK_LOCK, SRASTREAM_TEST_HOSTNAME="nodeB", SRASTREAM_TEST_KILL="checkpoint_written:3"))
    assert p.returncode == -9 and "resuming from checkpoint" in p.stderr and "fresh copies" not in p.stderr
    assert not _state(st)["holder"]["released"] and _state(st)["holder"]["host"] == "nodeB"
    p = dump(sra, st, out, [1, 2], "--chunk-spots", "1500", env=dict(FALLBACK_LOCK, SRASTREAM_TEST_HOSTNAME="nodeC"))
    assert "removed stale lock file" in p.stderr and "continuing in fresh copies" in p.stderr
    assert "copied and checked" in p.stderr
    assert _outputs(out, [1, 2]) == base and not st.exists()


def test_changed_partial_is_caught_by_its_checksum(many_baseline, tmp_path):
    """Bytes of a partial file changed behind srastream's back (same size): the counts and sizes still add up,
    the checksums recorded per chunk do not. The output is not handed over; the rerun converts again."""
    sra, ref, base = many_baseline
    st, out = tmp_path / "st", tmp_path / "out"
    _kill_at_checkpoint(sra, st, out, 3)
    (part,) = st.glob("slot_2.*.fastq.gz.partial")
    with open(part, "r+b") as f:
        f.seek(part.stat().st_size // 2)
        b = f.read(1)
        f.seek(-1, os.SEEK_CUR)
        f.write(bytes([b[0] ^ 0x40]))
    p = dump(sra, st, out, [1, 2], "--chunk-spots", "1500", check=False)
    assert p.returncode == 1 and "do not match the checksum recorded when they were written" in p.stderr, p.stderr
    assert "progress was discarded" in p.stderr and not (out / "slot2.fastq.gz").exists()
    dump(sra, st, out, [1, 2], "--chunk-spots", "1500")
    assert _outputs(out, [1, 2]) == base


def test_kill_after_the_failure_record_converts_again(many_baseline, tmp_path):
    """A kill between recording a failed verification and wiping STAGING used to leave the checkpoint: the
    next run verified it again without converting, recorded the same failure a second time, and every run
    after that stopped at once."""
    sra, ref, base = many_baseline
    st, out = tmp_path / "st", tmp_path / "out"
    _kill_at_checkpoint(sra, st, out, 14)
    state = _state(st)
    state["written"]["2"]["bases"] += 1
    (st / "state.json").write_text(json.dumps(state))
    p = dump(sra, st, out, [1, 2], "--chunk-spots", "1500", env={"SRASTREAM_TEST_KILL": "failure_recorded:1"},
             check=False)
    assert p.returncode == -9 and not (st / "state.json").exists()
    rec = tmp_path / "st.failed-state.json"
    assert len(json.loads(rec.read_text())["failures"]) == 1
    p = dump(sra, st, out, [1, 2], "--chunk-spots", "1500")
    assert "failed before" in p.stderr and "resuming from checkpoint" not in p.stderr
    assert _outputs(out, [1, 2]) == base and not rec.exists()


def test_require_in_step_fails_before_redoing_a_chunk(archives, tmp_path):
    """Zero-length reads after the first 10 000 spots of the first chunk: the chunk used to be converted by
    fg-sra, then again by fastq-dump, and only then refused (on every retry)."""
    sra, ref = archives("late_orphans")
    p = dump(sra, tmp_path / "st", tmp_path / "out", [1, 2], "--require-in-step", check=False)
    assert p.returncode == 1 and "--require-in-step: spots 1-12500: slot 2 has 1 zero-length reads" in p.stderr
    assert "redoing" not in p.stderr, p.stderr


def test_lock_lost_exits_75_also_when_the_engine_fails_first(many_baseline, tmp_path):
    """The process that took the lock over removes the old holder's chunk directory, so the old holder's
    engine fails, usually before its heartbeat notices the take-over: exit status 75 all the same."""
    sra, ref, base = many_baseline
    st, out = tmp_path / "st", tmp_path / "out"
    env, tag = tag_env({"SRASTREAM_TEST_FLOCK_ERRNO": "ENOLCK", "SRASTREAM_LOCK_HEARTBEAT": "60",
                        "SRASTREAM_TEST_KILL": "engine_started:1:STOP"})
    A = subprocess.Popen(_dump_args(sra, st, out, [1, 2], "--chunk-spots", "20000"), env=srastream_env(env),
                         stderr=subprocess.PIPE, text=True)
    try:
        _wait_for(lambda: A.poll() is not None or _stopped(A.pid), 120, "A to stop itself")
        owner = st / ".lock.owner"
        other = json.dumps({"pid": 99, "host": "nodeB", "start": 1, "token": "b"})
        (st / "x").write_text(other)
        os.replace(str(st / "x"), str(owner))
        for d in st.glob("run.*"):
            shutil.rmtree(d)
        A.send_signal(signal.SIGCONT)
        err = A.communicate(timeout=120)[1]
    finally:
        if A.poll() is None:
            A.kill()
            A.wait()
    assert A.returncode == 75 and "lost the lock" in err, err[-3000:]
    assert owner.read_text() == other
    assert wait_no_tagged_processes(tag) == []


FGSRA_OOM = """#!/bin/sh
"{real}" "$@" &
sleep 0.3
kill -KILL $$
"""


def test_engine_killed_by_sigkill_is_reported_as_such(archives, tmp_path):
    """fg-sra killed by SIGKILL (what an out-of-memory killer does) used to be reported as 'failed with exit
    code 1' with an empty log tail."""
    sra, _ = archives("many")
    d = tmp_path / "oombin"
    d.mkdir()
    (d / "fg-sra").write_text(FGSRA_OOM.format(real=shutil.which("fg-sra")))
    (d / "fg-sra").chmod(0o755)
    env, tag = tag_env({"PATH": "%s:%s" % (d, os.environ["PATH"])})
    p = dump(sra, tmp_path / "st", tmp_path / "out", [1, 2], env=env, check=False)
    assert p.returncode == 1, p.stderr[-2000:]
    assert "fg-sra spots 1-20000 was killed by signal 9 (SIGKILL) - out of memory?" in p.stderr, p.stderr[-2000:]
    assert wait_no_tagged_processes(tag) == []


# --------------------------------------------------------------------------- node-local flock, lock modes, generations

LOCK_TIMING = {"SRASTREAM_LOCK_HEARTBEAT": "0.2", "SRASTREAM_LOCK_STALE": "2", "SRASTREAM_LOCK_WAIT": "1"}
# flock that works only within a node (Lustre localflock, NFS local_lock=flock), seen from another node: it never
# conflicts with the holder's
NODE_LOCAL_FLOCK = "import sys; from srastream import cli, util; util._flock = lambda fd, op: None; " \
                   "sys.exit(cli.main(sys.argv[1:]))"


def _node_local_args(sra, st, out, slots, *extra):
    return [sys.executable, "-c", NODE_LOCAL_FLOCK] + _dump_args(sra, st, out, slots, *extra)[3:]


def test_node_local_flock_take_over_fences_and_stops_the_old_holder(archives, tmp_path):
    """A holds a node-local flock and is suspended in the middle of a chunk; B on another node gets "the same"
    flock. B used to continue in A's files without copying them (flock -> flock), A went on writing into them
    when it woke up (or, after its own hand-over, into its DESTs). Now B waits until A's owner file is stale,
    continues in checked copies, and A stops with 75 when it wakes up."""
    sra, ref = archives("many")
    st, out = tmp_path / "st", tmp_path / "out"
    envA, tag = tag_env(dict(LOCK_TIMING, SRASTREAM_TEST_KILL="partial_write:6:STOP"))
    A = subprocess.Popen(_dump_args(sra, st, out, [1, 2], "--chunk-spots", "4000"), env=srastream_env(envA),
                         stderr=subprocess.PIPE, text=True)
    B = None
    try:
        _wait_for(lambda: A.poll() is not None or _stopped(A.pid), 120, "A to stop itself")
        assert A.poll() is None, A.stderr.read()[-2000:]
        a = _state(st)
        assert a["holder"]["lock"] == "flock" and json.loads((st / ".lock.owner").read_text())["lock"] == "flock"
        envB = dict(LOCK_TIMING, SRASTREAM_TEST_HOSTNAME="nodeB", SRASTREAM_TEST_TAG=tag)
        B = subprocess.Popen(_node_local_args(sra, st, out, [1, 2], "--chunk-spots", "1500"),
                             env=srastream_env(envB), stderr=subprocess.PIPE, text=True)

        def b_continued():
            s = _state(st)
            return B.poll() is not None or (s is not None and s["generation"] != a["generation"] and
                                            s["chunks"] > a["chunks"])
        _wait_for(b_continued, 120, "B to take over and write a checkpoint")
        A.send_signal(signal.SIGCONT)  # A's relays go on writing into the files they have open
        errA = A.communicate(timeout=60)[1]
        errB = B.communicate(timeout=120)[1]
    finally:
        for p in (A, B):
            if p is not None and p.poll() is None:
                p.send_signal(signal.SIGCONT)
                p.kill()
                p.wait()
    assert A.returncode == 75 and "lost the lock" in errA, errA[-3000:]
    assert B.returncode == 0, errB[-3000:]
    assert "removed stale lock file" in errB and "continuing in fresh copies of the partial files" in errB
    for s in (1, 2):
        assert_same_records(ref[s], out / ("slot%d.fastq.gz" % s), bare_plus=True)
    assert not st.exists()
    assert wait_no_tagged_processes(tag) == []


def test_resume_on_another_host_copies_also_with_flock(many_baseline, tmp_path):
    """A flock holder on another host that did not release STAGING may still be running (its flock may have
    been node-local or lost): the resume continues in checked copies. After a SIGTERM (released) the next host
    continues in the same files."""
    sra, ref, base = many_baseline
    st, out = tmp_path / "st", tmp_path / "out"
    p = dump(sra, st, out, [1, 2], "--chunk-spots", "1500", check=False, env=dict(
        LOCK_TIMING, SRASTREAM_TEST_HOSTNAME="nodeA", SRASTREAM_TEST_KILL="checkpoint_written:2"))
    assert p.returncode == -9 and _state(st)["holder"]["lock"] == "flock"
    p = dump(sra, st, out, [1, 2], "--chunk-spots", "1500", check=False, env=dict(
        LOCK_TIMING, SRASTREAM_TEST_HOSTNAME="nodeB", SRASTREAM_TEST_KILL="checkpoint_written:4:TERM"))
    assert p.returncode == 128 + signal.SIGTERM, p.stderr[-2000:]
    assert "removed stale lock file" in p.stderr and "continuing in fresh copies" in p.stderr
    assert _state(st)["holder"]["released"]
    p = dump(sra, st, out, [1, 2], "--chunk-spots", "1500", env=dict(LOCK_TIMING, SRASTREAM_TEST_HOSTNAME="nodeC"))
    assert "resuming from checkpoint" in p.stderr and "fresh copies" not in p.stderr
    assert _outputs(out, [1, 2]) == base and not st.exists()


@pytest.mark.parametrize("a_mode,b_mode", [("flock", "file"), ("file", "flock")])
def test_flock_and_lock_file_holders_exclude_each_other(many_baseline, tmp_path, a_mode, b_mode):
    """A holder with flock and a process for which flock fails (or the other way round) used to run at once:
    the second one took the lock over and the first one failed with exit status 1."""
    sra, ref, base = many_baseline
    st, out = tmp_path / "st", tmp_path / "out"
    mode = {"flock": {}, "file": {"SRASTREAM_TEST_FLOCK_ERRNO": "ENOLCK"}}
    envA, tag = tag_env(dict(LOCK_TIMING, SRASTREAM_TEST_KILL="checkpoint_written:2:STOP", **mode[a_mode]))
    A = subprocess.Popen(_dump_args(sra, st, out, [1, 2], "--chunk-spots", "1500"), env=srastream_env(envA),
                         stderr=subprocess.PIPE, text=True)
    try:
        _wait_for(lambda: A.poll() is not None or _stopped(A.pid), 120, "A to stop itself")
        p = dump(sra, st, out, [1, 2], "--chunk-spots", "1500", env=dict(LOCK_TIMING, **mode[b_mode]), check=False)
        assert p.returncode == 75 and "locked by another srastream process (pid %d" % A.pid in p.stderr, p.stderr
        A.send_signal(signal.SIGCONT)
        errA = A.communicate(timeout=120)[1]
    finally:
        if A.poll() is None:
            A.send_signal(signal.SIGCONT)
            A.kill()
            A.wait()
    assert A.returncode == 0, errA[-2000:]
    assert _outputs(out, [1, 2]) == base and not st.exists()
    assert wait_no_tagged_processes(tag) == []


def test_complete_conversion_is_handed_over_without_copying(many_baseline, tmp_path):
    """A complete conversion has no writer left (its holder only hands it over): resumed on another host, it
    used to be copied in full first, which needs free space for the whole output once more."""
    sra, ref, base = many_baseline
    st, out = tmp_path / "st", tmp_path / "out"
    p = dump(sra, st, out, [1, 2], "--chunk-spots", "1500", check=False, env=dict(
        FALLBACK_LOCK, SRASTREAM_TEST_HOSTNAME="nodeA", SRASTREAM_TEST_KILL="complete_written:1"))
    assert p.returncode == -9 and _state(st)["complete"] and not _state(st)["holder"]["released"]
    p = dump(sra, st, out, [1, 2], "--chunk-spots", "1500", env=dict(FALLBACK_LOCK, SRASTREAM_TEST_HOSTNAME="nodeB"))
    assert "conversion complete" in p.stderr and "fresh copies" not in p.stderr and "copied" not in p.stderr
    assert _outputs(out, [1, 2]) == base and not st.exists()


def test_take_over_copy_checks_free_space_first(many_baseline, tmp_path):
    """A copy that does not fit used to fail with 'No space left on device' and no path, on every rerun."""
    sra, ref, base = many_baseline
    mnt = tmp_path / "small"
    mnt.mkdir()
    m = subprocess.run(["mount", "-t", "tmpfs", "-o", "size=6m", "tmpfs", str(mnt)], stdout=subprocess.PIPE,
                       stderr=subprocess.STDOUT, text=True)
    if m.returncode != 0:
        pytest.skip("cannot mount a small tmpfs here (needs root): %s" % m.stdout.strip())
    try:
        st, out = mnt / "st", tmp_path / "out"
        p = dump(sra, st, out, [1, 2], "--chunk-spots", "1500", check=False, env=dict(
            FALLBACK_LOCK, SRASTREAM_TEST_HOSTNAME="nodeA", SRASTREAM_TEST_KILL="checkpoint_written:12"))
        assert p.returncode == -9
        before = sorted(os.listdir(st))
        p = dump(sra, st, out, [1, 2], "--chunk-spots", "1500", check=False,
                 env=dict(FALLBACK_LOCK, SRASTREAM_TEST_HOSTNAME="nodeB"))
        assert p.returncode == 1 and "not enough free space in %s for the copies of the partial files" % st \
            in p.stderr, p.stderr[-2000:]
        assert "No space left" not in p.stderr
        assert [n for n in sorted(os.listdir(st)) if not n.startswith(".lock")] == \
            [n for n in before if not n.startswith(".lock")]  # nothing copied, the checkpoint kept
    finally:
        subprocess.run(["umount", "-l", str(mnt)])


def test_files_of_other_generations_are_removed(many_baseline, tmp_path):
    """Resumes on other hosts, each killed during or after its take-over copy: the copies of earlier runs used to
    stay until the end (STAGING two or three times the output)."""
    sra, ref, base = many_baseline
    st, out = tmp_path / "st", tmp_path / "out"

    def run(host, kill):
        return dump(sra, st, out, [1, 2], "--chunk-spots", "1500", check=False, env=dict(
            FALLBACK_LOCK, SRASTREAM_TEST_HOSTNAME=host, **({"SRASTREAM_TEST_KILL": kill} if kill else {})))

    def generations():
        return {n.split(".")[1] for n in os.listdir(st) if n.endswith(".partial")}
    assert run("nodeA", "checkpoint_written:3").returncode == -9
    assert run("nodeB", "state_tmp_written:1").returncode == -9  # copied, killed before its checkpoint
    assert len(generations()) == 2 and list(st.glob("state.json.tmp.*"))
    assert run("nodeC", "checkpoint_written:1").returncode == -9  # copied again, one chunk further
    assert generations() == {_state(st)["generation"]} and not list(st.glob("state.json.tmp.*"))
    p = run("nodeD", None)
    assert p.returncode == 0 and "copied and checked" in p.stderr
    assert _outputs(out, [1, 2]) == base and not st.exists()


def test_signal_right_after_the_take_over_checkpoint_keeps_the_copies(many_baseline, tmp_path):
    """SIGTERM (e.g. a job's time limit) right after the checkpoint naming the copies was renamed into place:
    the copies were deleted although the checkpoint named them, and the next run started over."""
    sra, ref, base = many_baseline
    st, out = tmp_path / "st", tmp_path / "out"
    p = dump(sra, st, out, [1, 2], "--chunk-spots", "1500", check=False, env=dict(
        FALLBACK_LOCK, SRASTREAM_TEST_HOSTNAME="nodeA", SRASTREAM_TEST_KILL="checkpoint_written:3"))
    assert p.returncode == -9
    p = dump(sra, st, out, [1, 2], "--chunk-spots", "1500", check=False, env=dict(
        FALLBACK_LOCK, SRASTREAM_TEST_HOSTNAME="nodeB", SRASTREAM_TEST_KILL="state_replaced:1:TERM"))
    assert p.returncode == 128 + signal.SIGTERM and "fresh copies" in p.stderr, p.stderr[-2000:]
    s = _state(st)
    assert s["holder"]["host"] == "nodeB" and s["holder"]["released"]
    assert all((st / ("slot_%d.%s.fastq.gz.partial" % (k, s["generation"]))).exists() for k in (1, 2))
    p = dump(sra, st, out, [1, 2], "--chunk-spots", "1500", env=dict(FALLBACK_LOCK, SRASTREAM_TEST_HOSTNAME="nodeC"))
    assert "resuming from checkpoint: 4.5 k of 20.0 k spots" in p.stderr and "starting over" not in p.stderr
    assert "fresh copies" not in p.stderr
    assert _outputs(out, [1, 2]) == base and not st.exists()


def test_kill_while_renaming_the_partial_files_resumes(many_baseline, tmp_path):
    """A run that adopts a checkpoint renames its partial files to its own generation: killed between two
    renames, the next run finds them under both names."""
    sra, ref, base = many_baseline
    st, out = tmp_path / "st", tmp_path / "out"
    p = dump(sra, st, out, [1, 2], "--chunk-spots", "1500", check=False, env={
        "SRASTREAM_TEST_KILL": "checkpoint_written:3:TERM"})
    assert p.returncode == 128 + signal.SIGTERM
    p = dump(sra, st, out, [1, 2], "--chunk-spots", "1500", check=False, env={
        "SRASTREAM_TEST_KILL": "partial_renamed:1"})
    assert p.returncode == -9
    s = _state(st)
    names = sorted(n for n in os.listdir(st) if n.endswith(".partial"))
    assert names == sorted(["slot_1.%s.fastq.gz.partial" % s["generation"], s["taking_over"]["2"]])
    p = dump(sra, st, out, [1, 2], "--chunk-spots", "1500")
    assert "resuming from checkpoint: 4.5 k of 20.0 k spots" in p.stderr and "starting over" not in p.stderr
    assert _outputs(out, [1, 2]) == base and not st.exists()
