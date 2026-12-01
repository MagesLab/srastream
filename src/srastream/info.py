"""``srastream info``: layout of a local archive as JSON."""

from __future__ import annotations

import json
import sys
import tempfile

from .archive import accession_of, id_range, locate_sra, offline_env, scan_layout, stored_totals
from .engines import fgsra_plan
from .util import UsageError, require_programs


def info(sra_path, spots: int = 100_000, out=None) -> int:
    if spots < 0:
        raise UsageError("--spots must be >= 0 (0 = all)")
    require_programs(["vdb-dump", "sra-stat"])
    named = locate_sra(sra_path)
    sra = named.resolve()
    with tempfile.TemporaryDirectory(prefix="srastream-info-") as td:
        env = offline_env(td)
        first, count = id_range(sra, env)
        last = first + count - 1 if spots <= 0 else min(first + count - 1, first + spots - 1)
        lay = scan_layout(sra, first, last, env)
        stored = stored_totals(sra, env)
    d = lay.describe()
    plan, reason = fgsra_plan(lay, list(range(1, lay.nslots + 1)))
    res = {
        "accession": accession_of(named),
        "path": str(sra),
        "size": sra.stat().st_size,
        "first_spot": first,
        "spot_count": count,
        "stored": stored,
        "layout_scanned_spots": d["spots"],
        "layout_complete": last == first + count - 1,
        "nslots": lay.nslots,
        "slots": d["slots"],
        "layouts": d["signatures"],
        "fg_sra_compatible": plan is not None,
        "fg_sra_incompatible_reason": reason,
    }
    json.dump(res, out or sys.stdout, indent=1)
    (out or sys.stdout).write("\n")
    return 0
