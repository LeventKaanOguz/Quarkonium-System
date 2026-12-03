#!/usr/bin/env python3
"""Cut the records of the report parity test (tests/test_report.cpp) out of the
results of the v1.4 sweeps: a few configurations, without what the tables
do not read (the wave-function bands, and states and widths of some sweeps).

    python3 tests/data/make_report_fixture.py results tests/data/report

tests/data/report/expected holds the tables the Python analysis of v1.4 wrote
from these records.
"""
import json
import sys
from pathlib import Path

TAGS = ("A-apt-coff-smeared", "A-const-coff-first", "A-const-con-first",
        "B-apt-coff-first", "C-gi-coff-s", "D-gi-coff-s", "D-gi-coff")
# the declared theory error is pooled over at least ten candidates
MORE = ("A-frozen-coff-smeared", "A-gi-coff-smeared", "B-const-coff-smeared",
        "B-gi-coff-smeared", "D-const-coff-s")
SWEEPS = ("main", "lm", "minuit", "floor", "floor0", "cv", "stats", "nested",
          "bopt", "joint", "joint2", "widths")
GRID = ("r0.02-R30", "r0.02-R60", "r0.05-R30", "r0.05-R60")


def names():
    for sweep in SWEEPS:
        for tag in TAGS:
            yield sweep, tag
    for tag in MORE:
        for sweep in ("main", "floor", "nested"):
            yield sweep, tag
    for tag in TAGS + MORE:
        for system in ("ccbar", "bbar"):
            yield "floor2", f"{tag}-{system}"
    for tag in TAGS:
        for shape in ("v2", "p4", "r"):
            yield "shape", f"{tag}-{shape}"
        yield "rel", f"{tag}-rel"
    for at in GRID:
        yield "bgrid", f"A-apt-coff-smeared-{at}"


def cut(sweep, run):
    for s in run["systems"]:
        if sweep not in ("main", "stats", "floor2"):
            s.pop("widths", None)
        if sweep not in ("main", "cv", "shape", "rel", "bgrid", "floor2", "stats",
                         "joint", "joint2"):
            s["states"] = []
        if sweep != "main":
            s.pop("basis", None)
        for x in s.get("states", []):
            x.pop("wavefunction_band", None)
            if sweep != "main" and x.get("wavefunction"):
                x["wavefunction"] = {"nodes": x["wavefunction"]["nodes"]}
    return run


def main(results, out):
    results, out = Path(results), Path(out)
    size = 0
    for sweep, name in names():
        src = results / sweep / f"{name}.json"
        if not src.exists():
            continue
        dst = out / sweep / f"{name}.json"
        dst.parent.mkdir(parents=True, exist_ok=True)
        dst.write_text(json.dumps(cut(sweep, json.loads(src.read_text())),
                                  separators=(",", ":"), allow_nan=False) + "\n")
        size += dst.stat().st_size
    print(f"{size / 1e3:.0f} kB")


if __name__ == "__main__":
    main(*sys.argv[1:3])
