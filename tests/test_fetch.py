"""``srastream fetch`` against a local Range server with fault injection."""

import hashlib
import json
import os
import random
import shutil
import subprocess
import sys
import time
from pathlib import Path

import pytest

from conftest import fastq_records, have_dump_tools, random_kills, run_srastream, srastream_env
from rangeserver import RangeServer

FIX = Path(__file__).parent / "fixtures"
ACC = "SRR29685223"
FAST = {"SRASTREAM_SEGMENT_BYTES": str(256 << 10), "SRASTREAM_RETRY_BASE": "0.01"}


@pytest.fixture
def server():
    s = RangeServer(seed=1)
    data = random.Random(7).randbytes(3 * (1 << 20) + 12345)
    s.files["blob"] = data
    s.data = data
    s.md5 = hashlib.md5(data).hexdigest()
    yield s
    s.close()


def fetch(server, outdir, *extra, env=None, url=True, md5=True, conns=4):
    args = ["fetch", ACC, "--outdir", outdir, "--connections", str(conns)]
    if url:
        args += ["--url", server.url + "/blob"]
    if md5:
        args += ["--md5", server.md5]
    e = dict(FAST)
    e.update(env or {})
    return run_srastream(args + list(extra), extra_env=e)


def final(outdir):
    return Path(outdir) / ACC / (ACC + ".sra")


def test_basic_download(server, tmp_path):
    p = fetch(server, tmp_path)
    assert p.returncode == 0, p.stderr
    assert final(tmp_path).read_bytes() == server.data
    assert sorted(os.listdir(tmp_path / ACC)) == [ACC + ".sra"]
    assert sum(1 for _, r in server.requests if r) >= 13  # parallel ranged requests
    # rerun: nothing to do
    p = fetch(server, tmp_path)
    assert p.returncode == 0 and "nothing to do" in p.stderr


def test_size_from_server(server, tmp_path):
    p = fetch(server, tmp_path, md5=False)
    assert p.returncode == 0, p.stderr
    assert "only the size was checked" in p.stderr
    assert final(tmp_path).read_bytes() == server.data


@pytest.mark.parametrize("faults", [
    {"drop_prob": 0.4},
    {"short_first": 5},
    {"bad_range_first": 4},
    {"error_first": 6},
    {"drop_prob": 0.2, "slow": 0.001, "error_first": 2, "short_first": 2},
])
def test_fault_injection_recovers(server, tmp_path, faults):
    server.faults.update(faults)
    p = fetch(server, tmp_path, "--size", str(len(server.data)))
    assert p.returncode == 0, p.stderr
    assert final(tmp_path).read_bytes() == server.data
    assert "retrying" in p.stderr


def test_corruption_detected_by_md5(server, tmp_path):
    server.faults["corrupt_first"] = 1
    p = fetch(server, tmp_path, "--size", str(len(server.data)))
    assert p.returncode == 1 and "md5 mismatch" in p.stderr
    assert not final(tmp_path).exists()
    assert not (tmp_path / ACC / (ACC + ".sra.part")).exists()
    p = fetch(server, tmp_path)  # starts over and succeeds
    assert p.returncode == 0 and final(tmp_path).read_bytes() == server.data


def test_no_range_support_fails_clearly(server, tmp_path):
    server.faults["no_range"] = True
    p = fetch(server, tmp_path, "--size", str(len(server.data)))
    assert p.returncode == 1 and "ignored the Range request" in p.stderr


def test_persistent_failure_gives_up(server, tmp_path):
    server.faults["error_first"] = 10 ** 6
    p = fetch(server, tmp_path, "--size", str(len(server.data)))
    assert p.returncode == 1 and "giving up" in p.stderr
    assert (tmp_path / ACC / (ACC + ".sra.part.progress.json")).exists()


@pytest.mark.parametrize("point", ["fetch_write:7", "segment_synced:6", "state_tmp_written:5", "before_rename:1"])
def test_kill_and_resume(server, tmp_path, point):
    p = fetch(server, tmp_path, env={"SRASTREAM_TEST_KILL": point})
    assert p.returncode == -9
    prog = tmp_path / ACC / (ACC + ".sra.part.progress.json")
    done = len(json.loads(prog.read_text())["segments_done"]) if prog.exists() else 0
    n_before = len(server.requests)
    p = fetch(server, tmp_path)
    assert p.returncode == 0, p.stderr
    if done:
        assert "resuming: %d of 13 segments" % done in p.stderr
        assert len(server.requests) - n_before == 1 + 13 - done  # size probe + missing segments only
    assert final(tmp_path).read_bytes() == server.data
    assert sorted(os.listdir(tmp_path / ACC)) == [ACC + ".sra"]


@pytest.mark.slow
def test_random_sigkill(server, tmp_path):
    server.faults["slow"] = 0.08
    rng = random.Random(3)
    t0 = time.time()
    p = fetch(server, tmp_path / "base", env={}, conns=3)
    assert p.returncode == 0, p.stderr
    baseline = time.time() - t0
    args = [sys.executable, "-m", "srastream", "fetch", ACC, "--outdir", str(tmp_path), "--connections", "3",
            "--url", server.url + "/blob", "--md5", server.md5]
    prog = tmp_path / ACC / (ACC + ".sra.part.progress.json")

    def progress():
        try:
            return len(json.loads(prog.read_text())["segments_done"])
        except (OSError, ValueError, KeyError):
            return None
    kills = random_kills(args, srastream_env(FAST), rng, baseline, progress)
    print("random SIGKILL test: %d kills before completion (baseline %.1f s)" % (kills, baseline))
    assert kills >= 2
    assert final(tmp_path).read_bytes() == server.data


def test_sdl_resolution_with_recorded_fixture(server, tmp_path):
    """The recorded SDL response, with the ODP link pointing at the local server."""
    sdl = json.loads((FIX / "sdl_SRR29685223.json").read_text())
    for f in sdl["result"][0]["files"]:
        if f["name"] == ACC:
            f["size"] = len(server.data)
            f["md5"] = server.md5
            f["locations"][0]["link"] = server.url + "/blob?sra-pub-run-odp"
    server.sdl_json = json.dumps(sdl)
    p = fetch(server, tmp_path, url=False, md5=False, env={"SRASTREAM_SDL_URL": server.url + "/sdl"})
    assert p.returncode == 0, p.stderr
    assert "normalized .sra from aws" in p.stderr and "md5 ok" in p.stderr
    assert final(tmp_path).read_bytes() == server.data


@pytest.mark.skipif(not have_dump_tools(), reason="sra-tools needed")
def test_fetch_then_dump(archives, tmp_path):
    sra, ref = archives("p2")
    s = RangeServer()
    try:
        data = Path(sra).read_bytes()
        s.files["SRR000002"] = data
        p = run_srastream(["fetch", "SRR000002", "--outdir", tmp_path / "dl", "--url", s.url + "/SRR000002",
                           "--md5", hashlib.md5(data).hexdigest()], extra_env=FAST)
        assert p.returncode == 0, p.stderr
    finally:
        s.close()
    out = tmp_path / "o" / "R2.fastq.gz"
    p = run_srastream(["dump", tmp_path / "dl" / "SRR000002", "--workdir", tmp_path / "st", "--read", "2=%s" % out])
    assert p.returncode == 0, p.stderr
    assert [r[1] for r in fastq_records(out)] == [r[1] for r in fastq_records(ref[2])]
    shutil.rmtree(tmp_path / "dl")


def test_size_probe_retries(server, tmp_path):
    server.faults["error_first"] = 3
    p = fetch(server, tmp_path)
    assert p.returncode == 0, p.stderr
    assert final(tmp_path).read_bytes() == server.data


# --------------------------------------------------------------------------- v0.2.0 regressions

def test_trickling_connection_is_dropped_and_resumed(server, tmp_path):
    """A connection that trickles a few bytes now and then never hits the socket timeout;
    --min-speed/--min-speed-time drop it and resume the request where it stopped."""
    server.faults["trickle_first"] = 2
    t0 = __import__("time").time()
    p = fetch(server, tmp_path, "--min-speed", "100k", "--min-speed-time", "1", "--size", str(len(server.data)),
              conns=2)
    assert p.returncode == 0, p.stderr
    assert "below --min-speed" in p.stderr
    assert __import__("time").time() - t0 < 40
    assert final(tmp_path).read_bytes() == server.data


def test_min_speed_resumes_from_current_offset(server, tmp_path):
    """The retry of a too-slow request asks for the rest of the segment, not all of it."""
    server.faults["trickle_first"] = 1
    p = fetch(server, tmp_path, "--min-speed", "100k", "--min-speed-time", "1", "--size", str(len(server.data)),
              conns=1)
    assert p.returncode == 0, p.stderr
    starts = [int(r.split("=")[1].split("-")[0]) for _, r in server.requests if r and r != "bytes=0-0"]
    seg = 256 << 10
    assert any(s % seg for s in starts), starts  # a request resumed inside a segment
    assert final(tmp_path).read_bytes() == server.data


def test_concurrent_fetches_are_locked(server, tmp_path):
    server.faults["slow"] = 0.15
    args = [sys.executable, "-m", "srastream", "fetch", ACC, "--outdir", str(tmp_path), "--connections", "2",
            "--url", server.url + "/blob", "--md5", server.md5]
    env = srastream_env(dict(FAST, SRASTREAM_LOCK_WAIT="1"))
    first = subprocess.Popen(args, env=env, stderr=subprocess.PIPE, text=True)
    import time
    deadline = time.time() + 30
    while time.time() < deadline and not (tmp_path / ACC / (ACC + ".sra.part")).exists():
        time.sleep(0.05)
    second = subprocess.run(args, env=env, stderr=subprocess.PIPE, text=True, timeout=120)
    assert second.returncode == 75 and "locked by another srastream process" in second.stderr, second.stderr
    assert first.wait(120) == 0, first.stderr.read()
    assert final(tmp_path).read_bytes() == server.data
    assert sorted(os.listdir(tmp_path / ACC)) == [ACC + ".sra"]


def test_fetch_lock_fallback_without_flock(server, tmp_path):
    p = fetch(server, tmp_path, env={"SRASTREAM_TEST_FLOCK_ERRNO": "ENOLCK"})
    assert p.returncode == 0, p.stderr
    assert "flock) does not work" in p.stderr
    assert sorted(os.listdir(tmp_path / ACC)) == [ACC + ".sra"]


def test_free_space_checked_before_allocating(server, tmp_path):
    p = fetch(server, tmp_path, "--size", str(10 ** 18), md5=False)
    assert p.returncode == 1 and "not enough free space" in p.stderr, p.stderr
    assert not (tmp_path / ACC / (ACC + ".sra.part")).exists()
    assert not (tmp_path / ACC).exists()  # no empty directory left behind


def test_md5_mismatch_is_recorded_and_a_repeat_refused(server, tmp_path):
    wrong = "0" * 32
    for i in (1, 2):
        p = fetch(server, tmp_path, md5=False, *("--md5", wrong))
        assert p.returncode == 1 and "md5 mismatch" in p.stderr
        prog = json.loads((tmp_path / ACC / (ACC + ".sra.part.progress.json")).read_text())
        assert len(prog["md5_mismatches"]) == i and prog["md5_mismatches"][-1]["got"] == server.md5
        assert not (tmp_path / ACC / (ACC + ".sra.part")).exists()
    assert "an earlier download" in p.stderr
    n = len(server.requests)
    p = fetch(server, tmp_path, md5=False, *("--md5", wrong))
    assert p.returncode == 1 and "same wrong content twice" in p.stderr
    assert [r for _, r in server.requests[n:]] in ([], ["bytes=0-0"])  # not downloaded a third time


def _sdl_two_sources(server, aws_path, ncbi_path="/blob"):
    sdl = json.loads((FIX / "sdl_SRR29685223.json").read_text())
    for f in sdl["result"][0]["files"]:
        if f["name"] == ACC:
            f["size"] = len(server.data)
            f["md5"] = server.md5
            f["locations"] = [
                {"service": "ncbi", "region": "be-md", "link": server.url + ncbi_path + "?ncbi"},
                {"service": "gs", "payRequired": True, "link": server.url + "/blob?gs"},
                {"service": "s3", "region": "us-east-1", "link": server.url + aws_path + "?sra-pub-run-odp"}]
    server.sdl_json = json.dumps(sdl)
    return {"SRASTREAM_SDL_URL": server.url + "/sdl"}


def test_source_auto_falls_over_to_ncbi_when_aws_is_missing(server, tmp_path):
    env = _sdl_two_sources(server, "/missing")
    p = fetch(server, tmp_path, url=False, md5=False, env=env)
    assert p.returncode == 0, p.stderr
    assert "normalized .sra from aws" in p.stderr and "falling over to ncbi" in p.stderr
    assert final(tmp_path).read_bytes() == server.data
    assert not any("gs" in path for path, _ in server.requests)  # never the pay-required location
    # --source aws: no fall-over
    shutil.rmtree(tmp_path / ACC)
    p = fetch(server, tmp_path, "--source", "aws", url=False, md5=False, env=env)
    assert p.returncode == 1 and "aws location failed" in p.stderr and "falling over" not in p.stderr
    # --source ncbi: straight from NCBI
    n = len(server.requests)
    p = fetch(server, tmp_path, "--source", "ncbi", url=False, md5=False, env=env)
    assert p.returncode == 0 and "normalized .sra from ncbi" in p.stderr
    assert not any("odp" in path for path, _ in server.requests[n:])


def test_source_auto_fall_over_continues_the_same_part(server, tmp_path):
    """AWS fails persistently after some segments: NCBI continues the same .part (same size and md5)."""
    server.files["flaky"] = server.data
    env = _sdl_two_sources(server, "/flaky")
    p = fetch(server, tmp_path, url=False, md5=False, env=dict(env, SRASTREAM_TEST_KILL="segment_synced:5"))
    assert p.returncode == -9
    del server.files["flaky"]  # now 404
    n = len(server.requests)
    p = fetch(server, tmp_path, url=False, md5=False, env=env)
    assert p.returncode == 0, p.stderr
    assert "falling over to ncbi" in p.stderr and "same file: size and md5 identical" in p.stderr
    ncbi = [r for path, r in server.requests[n:] if "ncbi" in path and r != "bytes=0-0"]
    assert 0 < len(ncbi) < 13
    assert final(tmp_path).read_bytes() == server.data


def test_source_auto_retries_from_ncbi_after_md5_mismatch(server, tmp_path):
    server.files["bad"] = bytes([server.data[0] ^ 1]) + server.data[1:]
    env = _sdl_two_sources(server, "/bad")
    p = fetch(server, tmp_path, url=False, md5=False, env=env)
    assert p.returncode == 0, p.stderr
    assert "md5 mismatch" in p.stderr and "downloading again from ncbi" in p.stderr
    assert final(tmp_path).read_bytes() == server.data


def test_changed_object_between_runs_starts_over(server, tmp_path):
    """No md5 known: the ETag recorded in the progress file detects that the object changed."""
    server.set_file("blob", server.data)
    p = fetch(server, tmp_path, md5=False, env={"SRASTREAM_TEST_KILL": "segment_synced:4"})
    assert p.returncode == -9
    prog = json.loads((tmp_path / ACC / (ACC + ".sra.part.progress.json")).read_text())
    assert prog["validators"][server.url + "/blob"]["etag"]
    new = random.Random(99).randbytes(len(server.data))
    server.set_file("blob", new)
    n = len(server.if_ranges)
    p = fetch(server, tmp_path, md5=False)
    assert p.returncode == 0, p.stderr
    assert "changed on the server" in p.stderr and "starting the download over" in p.stderr
    assert any(server.if_ranges[n:])  # resumed requests carried If-Range
    assert final(tmp_path).read_bytes() == new


def test_changed_object_during_a_run_starts_over(server, tmp_path):
    server.set_file("blob", server.data)
    new = random.Random(98).randbytes(len(server.data))
    server.next_files["blob"] = new
    server.faults["change_after"] = 4
    p = fetch(server, tmp_path, md5=False, conns=2)
    assert p.returncode == 0, p.stderr
    assert "changed on the server" in p.stderr
    assert final(tmp_path).read_bytes() == new


def test_sdl_incomplete_read_is_retried(server, tmp_path):
    sdl = json.loads((FIX / "sdl_SRR29685223.json").read_text())
    for f in sdl["result"][0]["files"]:
        if f["name"] == ACC:
            f["size"] = len(server.data)
            f["md5"] = server.md5
            f["locations"][0]["link"] = server.url + "/blob?sra-pub-run-odp"
    server.sdl_json = json.dumps(sdl)
    server.faults["sdl_incomplete_first"] = 2
    p = fetch(server, tmp_path, url=False, md5=False, env={"SRASTREAM_SDL_URL": server.url + "/sdl"})
    assert p.returncode == 0, p.stderr
    assert "SDL query failed (attempt 1/5)" in p.stderr and "Traceback" not in p.stderr
    assert final(tmp_path).read_bytes() == server.data


def test_unwritable_outdir_is_a_clean_error(server, tmp_path):
    (tmp_path / "file").write_text("x")
    p = run_srastream(["fetch", ACC, "--outdir", tmp_path / "file" / "sub", "--url", server.url + "/blob"],
                      extra_env=FAST)
    assert p.returncode == 1 and "Traceback" not in p.stderr
    assert "Not a directory" in p.stderr and "hint:" in p.stderr


# --------------------------------------------------------------------------- v0.3.0

@pytest.mark.parametrize("acc,msg", [(".", "invalid accession"), ("..", "invalid accession"),
                                     ("../x", "invalid accession"), ("SRX19851029", "not a run accession"),
                                     ("GSM7127812", "not a run accession")])
def test_accession_checked_before_anything_is_created(server, tmp_path, acc, msg):
    out = tmp_path / "f" / "out"
    p = run_srastream(["fetch", acc, "--outdir", out, "--url", server.url + "/blob"], extra_env=FAST)
    assert p.returncode == 2 and msg in p.stderr, p.stderr  # an invalid command line
    assert not (tmp_path / "f").exists()
    assert server.requests == []


def test_lower_case_accession(server, tmp_path):
    p = run_srastream(["fetch", ACC.lower(), "--outdir", tmp_path, "--url", server.url + "/blob", "--md5",
                       server.md5], extra_env=FAST)
    assert p.returncode == 0, p.stderr
    assert final(tmp_path).read_bytes() == server.data


def test_existing_file_is_md5_verified(server, tmp_path):
    assert fetch(server, tmp_path).returncode == 0
    data = bytearray(server.data)
    data[1000] ^= 1
    final(tmp_path).write_bytes(bytes(data))  # same size, other content
    p = fetch(server, tmp_path)
    assert p.returncode == 1 and "md5 is" in p.stderr and "remove it" in p.stderr, p.stderr
    p = fetch(server, tmp_path, md5=False)  # without a known md5 only the size can be checked
    assert p.returncode == 0 and "no md5 known" in p.stderr


def test_progress_file_left_after_the_rename_is_removed(server, tmp_path):
    p = fetch(server, tmp_path, env={"SRASTREAM_TEST_KILL": "renamed"})
    assert p.returncode == -9
    assert (tmp_path / ACC / (ACC + ".sra.part.progress.json")).exists()
    p = fetch(server, tmp_path)
    assert p.returncode == 0 and "nothing to do" in p.stderr and "left by an earlier run" in p.stderr
    assert sorted(os.listdir(tmp_path / ACC)) == [ACC + ".sra"]
    assert final(tmp_path).read_bytes() == server.data


def test_lock_taken_over_stops_the_fetch_without_renaming(server, tmp_path):
    """Fallback lock: another process took the lock over (this one was suspended, as far as the other can
    tell). The download used to go on, rename its file into place and exit 0; now it stops with 75."""
    server.faults["slow"] = 0.15
    args = [sys.executable, "-m", "srastream", "fetch", ACC, "--outdir", str(tmp_path), "--connections", "2",
            "--url", server.url + "/blob", "--md5", server.md5]
    env = srastream_env(dict(FAST, SRASTREAM_TEST_FLOCK_ERRNO="ENOLCK", SRASTREAM_LOCK_HEARTBEAT="0.2"))
    p = subprocess.Popen(args, env=env, stderr=subprocess.PIPE, text=True)
    d = tmp_path / ACC
    deadline = time.time() + 30
    while time.time() < deadline and not (d / (ACC + ".sra.part")).exists():
        time.sleep(0.05)
    owner = d / ".srastream-fetch.lock.owner"
    other = json.dumps({"pid": 99, "host": "nodeB", "start": 1, "token": "b"})
    (d / "x").write_text(other)
    os.replace(str(d / "x"), str(owner))
    err = p.communicate(timeout=120)[1]
    assert p.returncode == 75, err[-2000:]
    assert "lost the lock" in err and "taken over by pid 99 on host nodeB" in err
    assert not final(tmp_path).exists() and "md5 ok" not in err
    assert owner.read_text() == other  # the new holder's file is left alone


def test_resume_from_another_url_needs_an_md5(server, tmp_path):
    """Without an md5 the bytes of a partial download from another URL cannot be shown to be the same file:
    they used to be continued (the result mixed two objects, logged as 'same file')."""
    other = random.Random(8).randbytes(len(server.data))
    server.files["other"] = other
    p = fetch(server, tmp_path, md5=False, conns=1, env={"SRASTREAM_TEST_KILL": "segment_synced:5"})
    assert p.returncode == -9
    p = run_srastream(["fetch", ACC, "--outdir", tmp_path, "--connections", "1", "--url", server.url + "/other"],
                      extra_env=FAST)
    assert p.returncode == 0, p.stderr
    assert "came from another URL" in p.stderr and "starting over" in p.stderr
    assert "same file: size and md5 identical" not in p.stderr
    assert final(tmp_path).read_bytes() == other
    # the same URL without an md5 is resumed (its ETag/Last-Modified tell whether the object changed)
    p = fetch(server, tmp_path / "again", md5=False, conns=1, env={"SRASTREAM_TEST_KILL": "segment_synced:5"})
    assert p.returncode == -9
    p = fetch(server, tmp_path / "again", md5=False, conns=1)
    assert p.returncode == 0 and "resuming: 4 of 13 segments" in p.stderr, p.stderr  # killed before the 5th was recorded
    assert final(tmp_path / "again").read_bytes() == server.data
