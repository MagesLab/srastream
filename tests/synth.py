"""Build small synthetic SRA archives with the sra-tools loaders, for tests.

Two loaders are used, because each can produce only some layouts:

* ``latf-load`` (the loader behind most modern SRA runs): 1 or 2 reads per spot,
  optional original read names, variable read lengths, and *orphans*: a spot whose
  mate is missing from one of the input files gets a zero-length read there, typed
  technical by the loader (exactly what real orphan-containing runs look like).
* ``fastq-load`` with an experiment XML ``SPOT_DESCRIPTOR``: any fixed layout of
  technical and biological reads (e.g. 10x I1/I2/R1/R2 = T10,T10,B28,B90).

``vdb-copy -x QUALITY`` of a fastq-load table gives an SRA-Lite-like archive whose
qualities are synthesised (``?``) by the schema.

All builders return the path of a single-file ``.sra`` (``kar -c``) archive.
"""

from __future__ import annotations

import os
import random
import shutil
import subprocess
from pathlib import Path

TOOLS = ("latf-load", "fastq-load", "kar", "vdb-copy")


def have_loaders() -> bool:
    return all(shutil.which(t) for t in TOOLS)


def _rs(rng, n):
    return "".join(rng.choice("ACGTN" if rng.random() < 0.01 else "ACGT") for _ in range(n))


def _rq(rng, n, alphabet="F:,#"):
    return "".join(rng.choice(alphabet) for _ in range(n))


def _run(cmd, cwd, env=None):
    p = subprocess.run(cmd, cwd=cwd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, env=env)
    if p.returncode != 0:
        raise RuntimeError("%s failed (%d):\n%s" % (cmd[0], p.returncode, p.stdout[-3000:]))
    return p.stdout


def _kar(vdb: Path, out: Path):
    if out.exists():
        out.unlink()
    _run(["kar", "-c", str(out), "-d", str(vdb), "-f"], cwd=vdb.parent)
    shutil.rmtree(vdb)
    return out


def make_latf(workdir, name, nspots, r1len=28, r2len=150, *, drop_r1=(), drop_r2=(),
              keep_names=False, trim_r2=False, seed=1, qual_alphabet="F:,#"):
    """Paired (r2len set) or single-read (r2len None) archive via latf-load.

    ``drop_r1``/``drop_r2``: 1-based record numbers missing from that file, which
    become zero-length reads in the archive (or, if missing in both, no spot).
    ``trim_r2``: random R2 lengths in [r2len//2, r2len] (variable-length reads).
    """
    rng = random.Random(seed)
    wd = Path(workdir)
    wd.mkdir(parents=True, exist_ok=True)
    f1p, f2p = wd / (name + "_R1.fastq"), wd / (name + "_R2.fastq")
    drop_r1, drop_r2 = set(drop_r1), set(drop_r2)
    with open(f1p, "w") as f1, open(f2p, "w") as f2:
        for i in range(1, nspots + 1):
            nm = "@A00123:45:HXXXXDSXY:3:%d:%d:%d" % (1101 + i // 5000, 1000 + (i // 100) % 3000, 1000 + i % 100)
            if i not in drop_r1:
                f1.write("%s 1:N:0:ACGTACGT\n%s\n+\n%s\n" % (nm, _rs(rng, r1len), _rq(rng, r1len, qual_alphabet)))
            if r2len and i not in drop_r2:
                n2 = rng.randint(r2len // 2, r2len) if trim_r2 else r2len
                f2.write("%s 2:N:0:ACGTACGT\n%s\n+\n%s\n" % (nm, _rs(rng, n2), _rq(rng, n2, qual_alphabet)))
    vdb = wd / (name + ".vdb")
    if vdb.exists():
        shutil.rmtree(vdb)
    cmd = ["latf-load", "-p", "ILLUMINA", "--quality", "PHRED_33", "-o", str(vdb), "-t", str(wd)]
    if not keep_names:
        cmd.append("--no-readnames")
    if r2len:
        cmd += ["-1", str(f1p), "-2", str(f2p)]
    else:
        cmd += [str(f1p)]
    _run(cmd, cwd=wd)
    f1p.unlink()
    f2p.unlink()
    return _kar(vdb, wd / (name + ".sra"))


_EXP = """<EXPERIMENT_SET><EXPERIMENT alias="e1" accession="SRX000001" center_name="X">
<TITLE>t</TITLE><STUDY_REF accession="SRP000001"/>
<DESIGN><DESIGN_DESCRIPTION>d</DESIGN_DESCRIPTION><SAMPLE_DESCRIPTOR accession="SRS000001"/>
<LIBRARY_DESCRIPTOR><LIBRARY_STRATEGY>RNA-Seq</LIBRARY_STRATEGY><LIBRARY_SOURCE>TRANSCRIPTOMIC</LIBRARY_SOURCE>
<LIBRARY_SELECTION>cDNA</LIBRARY_SELECTION><LIBRARY_LAYOUT>%(layout)s</LIBRARY_LAYOUT></LIBRARY_DESCRIPTOR>
<SPOT_DESCRIPTOR><SPOT_DECODE_SPEC><SPOT_LENGTH>%(spotlen)d</SPOT_LENGTH>
%(specs)s
</SPOT_DECODE_SPEC></SPOT_DESCRIPTOR></DESIGN>
<PLATFORM><ILLUMINA><INSTRUMENT_MODEL>Illumina NovaSeq 6000</INSTRUMENT_MODEL></ILLUMINA></PLATFORM>
</EXPERIMENT></EXPERIMENT_SET>
"""
_SPEC = ("<READ_SPEC><READ_INDEX>%d</READ_INDEX><READ_CLASS>%s</READ_CLASS>"
         "<READ_TYPE>Forward</READ_TYPE><BASE_COORD>%d</BASE_COORD></READ_SPEC>")
_RUN = """<RUN_SET><RUN accession="SRR000001" alias="r1" center_name="X"><EXPERIMENT_REF accession="SRX000001"/>
<DATA_BLOCK><FILES><FILE filename="%s" filetype="fastq" quality_scoring_system="phred"
quality_encoding="ascii" ascii_offset="!"/></FILES></DATA_BLOCK></RUN></RUN_SET>
"""


def make_layout(workdir, name, nspots, layout, *, seed=1, lite=False, qual_alphabet="F:,#"):
    """Fixed multi-read layout via fastq-load, e.g. ``[(10,'T'),(10,'T'),(28,'B'),(90,'B')]``.

    Original names (``r<i>``) are kept by this loader. ``lite``: drop the stored
    qualities (SRA-Lite-like, constant ``?`` qualities) and name the file ``.sralite``.
    """
    rng = random.Random(seed)
    wd = Path(workdir)
    wd.mkdir(parents=True, exist_ok=True)
    total = sum(l for l, _ in layout)
    fq = wd / (name + ".fastq")
    with open(fq, "w") as f:
        for i in range(1, nspots + 1):
            f.write("@r%d\n%s\n+\n%s\n" % (i, _rs(rng, total), _rq(rng, total, qual_alphabet)))
    specs, coord = [], 1
    for idx, (ln, typ) in enumerate(layout):
        specs.append(_SPEC % (idx, "Technical Read" if typ == "T" else "Application Read", coord))
        coord += ln
    nbio = sum(1 for _, t in layout if t == "B")
    (wd / "exp.xml").write_text(_EXP % {"layout": "<PAIRED/>" if nbio > 1 else "<SINGLE/>",
                                        "spotlen": total, "specs": "\n".join(specs)})
    (wd / "run.xml").write_text(_RUN % fq.name)
    vdb = wd / (name + ".vdb")
    if vdb.exists():
        shutil.rmtree(vdb)
    _run(["fastq-load", "-r", str(wd / "run.xml"), "-e", str(wd / "exp.xml"), "-i", str(wd),
          "-o", str(vdb)], cwd=wd)
    fq.unlink()
    (wd / "exp.xml").unlink()
    (wd / "run.xml").unlink()
    if lite:
        lvdb = wd / (name + ".lite.vdb")
        if lvdb.exists():
            shutil.rmtree(lvdb)
        _run(["vdb-copy", "-x", "QUALITY,ORIGINAL_QUALITY", str(vdb), str(lvdb)], cwd=wd)
        shutil.rmtree(vdb)
        out = _kar(lvdb, wd / (name + ".sralite"))
        return out
    return _kar(vdb, wd / (name + ".sra"))


def reference_dump(sra, outdir):
    """fasterq-dump --split-files --include-technical, the reference output.
    Returns {slot: path} of the files written."""
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    settings = outdir / "offline.mkfg"  # no remote access / cloud probing by sra-tools
    settings.write_text('/repository/remote/disabled = "true"\n/libs/cloud/provider = "none"\n'
                        '/libs/cloud/report_instance_identity = "false"\n')
    env = dict(os.environ, NCBI_SETTINGS=str(settings))
    _run(["fasterq-dump", "--split-files", "--include-technical", "-e", "2", "-O", str(outdir),
          "-t", str(outdir), str(Path(sra).resolve())], cwd=outdir, env=env)
    settings.unlink()
    res = {}
    for p in outdir.iterdir():
        stem = p.name[: -len(".fastq")] if p.name.endswith(".fastq") else None
        if stem is None:
            continue
        if "_" in stem and stem.rsplit("_", 1)[1].isdigit():
            res[int(stem.rsplit("_", 1)[1])] = p
        else:
            res[0] = p  # unsplit name
    return res
