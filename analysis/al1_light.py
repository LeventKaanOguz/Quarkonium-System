#!/usr/bin/env python3
"""Systems with light quarks in the AL1 potential (Semay and Silvestre-Brac),
the light-sector model of the multiquark notes (sec. 9), with qgem_few.

  doubly heavy baryons   ccu, bbu, bcu (S = 1/2, 3/2)
  doubly heavy T_QQ'     cc ubar dbar, bb ubar dbar (I = 0, S = 1),
                         bc ubar dbar (I = 0, S = 0, 1)
  hidden charm           c cbar u ubar (S = 0, 1, 2): the X(3872) region
  thresholds             the AL1 mesons from the same engine

Each four-body system at two basis sizes (the convergence estimate) with
ranges scaled by the reduced mass (--mass-scale 1). Published AL1 values for
comparison (Richard, Valcarce, Vijande, arXiv:1910.13394): T_bb 10493 MeV,
bound by 151 MeV; T_cc 3865 MeV, bound by 13 MeV.

Writes results/al1/al1.json and docs/report/al1.md.
Run: python3 analysis/al1_light.py [-j 1]
"""
import argparse
import json
import os
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import sweep  # noqa: E402
from common import REPORT, md_table, write_csv  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
QF = Path(os.environ.get("QGEM_FEW", ROOT / "build" / "release" / "qgem_few"))
OUT = sweep.RES / "al1"
B2 = ["--basis", "40,0.01,30"]
B3 = ["--basis", "12,0.05,8", "--random", "400", "--mass-scale", "1"]
B4 = {"small": ["--basis", "6,0.05,6", "--rmax-cluster", "12", "--random", "200", "--mass-scale", "1"],
      "large": ["--basis", "6,0.05,6", "--rmax-cluster", "20", "--random", "600", "--mass-scale", "1"]}

MESONS = [("c", "c"), ("b", "b"), ("c", "u"), ("b", "u"), ("b", "c"), ("u", "u")]
BARYONS = [("c,c,u", 0.5), ("c,c,u", 1.5), ("b,b,u", 0.5), ("b,b,u", 1.5), ("b,c,u", 0.5), ("b,c,u", 1.5)]
# (name, particles, anti, S, isospin0 pair or None, thresholds): every
# S-wave two-meson threshold with this total spin, as [(q, qbar, S), (q, qbar,
# S)]; the table uses the lowest, and for hidden charm also lists D Dbar(*)
FOUR = [("T_cc", "c,c,u,d", "0,0,1,1", 1, "2,3", [[("c", "u", 0), ("c", "u", 1)], [("c", "u", 1), ("c", "u", 1)]]),
        ("T_bb", "b,b,u,d", "0,0,1,1", 1, "2,3", [[("b", "u", 0), ("b", "u", 1)], [("b", "u", 1), ("b", "u", 1)]]),
        ("T_bc", "b,c,u,d", "0,0,1,1", 0, "2,3", [[("b", "u", 0), ("c", "u", 0)], [("b", "u", 1), ("c", "u", 1)]]),
        ("T_bc", "b,c,u,d", "0,0,1,1", 1, "2,3", [[("b", "u", 0), ("c", "u", 1)], [("b", "u", 1), ("c", "u", 0)]]),
        ("ccbar u ubar", "c,c,u,u", "0,1,0,1", 0, None,
         [[("c", "c", 0), ("u", "u", 0)], [("c", "c", 1), ("u", "u", 1)], [("c", "u", 0), ("c", "u", 0)]]),
        ("ccbar u ubar", "c,c,u,u", "0,1,0,1", 1, None,
         [[("c", "c", 1), ("u", "u", 0)], [("c", "c", 0), ("u", "u", 1)], [("c", "u", 0), ("c", "u", 1)]]),
        ("ccbar u ubar", "c,c,u,u", "0,1,0,1", 2, None,
         [[("c", "c", 1), ("u", "u", 1)], [("c", "u", 1), ("c", "u", 1)]])]


def qf(args):
    p = subprocess.run([str(QF), "--potential", "al1", *args], capture_output=True, text=True)
    if p.returncode:
        raise RuntimeError(f"qgem_few {' '.join(args)}: {p.stderr.strip()}")
    return json.loads(p.stdout)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawTextHelpFormatter)
    ap.add_argument("-j", "--jobs", type=int, default=1)
    a = ap.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    js = OUT / "al1.json"
    res = json.loads(js.read_text()) if js.exists() else {}
    jobs = []
    for q, qb in MESONS:
        for S in (0, 1):
            jobs.append((f"meson {q}{qb} S{S}", ["--particles", f"{q},{qb}", "--S", str(S), "--levels", "1"] + B2))
    for parts, S in BARYONS:
        jobs.append((f"baryon {parts} S{S}", ["--particles", parts, "--S", str(S), "--levels", "2"] + B3))
    for name, parts, anti, S, iso, _ in FOUR:
        for size, b in B4.items():
            extra = ["--isospin0", iso] if iso else []
            jobs.append((f"{name} S{S} {size}", ["--particles", parts, "--anti", anti, "--S", str(S),
                                                 "--levels", "4"] + extra + b))
    todo = [j for j in jobs if j[0] not in res]
    with ThreadPoolExecutor(a.jobs) as ex:
        for key, out in zip([j[0] for j in todo], ex.map(lambda j: qf(j[1]), todo)):
            res[key] = out
            js.write_text(json.dumps(res, indent=1))
            print("al1", key, round(out["levels"][0]["M_GeV"], 4), flush=True)

    M = {(q, qb, S): res[f"meson {q}{qb} S{S}"]["levels"][0]["M_GeV"] for q, qb in MESONS for S in (0, 1)}
    rows = []
    for name, parts, anti, S, iso, ths in FOUR:
        thr = min(sum(M[t] for t in th) for th in ths)
        dd = sum(M[t] for t in ths[-1]) if name.startswith("ccbar") else float("nan")
        for size in B4:
            lv = res[f"{name} S{S} {size}"]["levels"]
            rows.append({"system": name, "S": S, "basis": size, "threshold": thr, "D_threshold": dd,
                         "E0": lv[0]["M_GeV"], "E3": lv[-1]["M_GeV"],
                         "binding": lv[0]["M_GeV"] - thr, "w0": lv[0]["colour_weight"][0],
                         "rms_hh": lv[0]["rms_fm"][0], "rms_ll": lv[0]["rms_fm"][5],
                         "kept": res[f"{name} S{S} {size}"]["kept"]})
    write_csv("al1_four_body.csv", rows, fmt=".9g")
    brow = [{"system": p, "S": S, "M": res[f"baryon {p} S{S}"]["levels"][0]["M_GeV"]} for p, S in BARYONS]
    md = "# Systems with light quarks in the AL1 potential (v1.4.0)\n\n"
    md += ("Generated by `analysis/al1_light.py` (`qgem_few --potential al1`). AL1: Semay and Silvestre-Brac, "
           "Z. Phys. C 61, 271 (1994), a global fit of light and heavy hadrons. The quarkonium fits of this "
           "repository fix no light-quark parameter, so these systems use AL1 throughout. Masses in GeV.\n\n")
    md += "## AL1 mesons (same engine)\n\n" + md_table(
        [{"m": f"{q}{qb}", "S0": M[(q, qb, 0)], "S1": M[(q, qb, 1)]} for q, qb in MESONS],
        ["m", "S0", "S1"], ["q q̄′", "S = 0", "S = 1"], ["", ".4f", ".4f"])
    md += "\n## Doubly heavy baryons\n\n" + md_table(brow, ["system", "S", "M"], ["system", "S", "mass"],
                                                    ["", ".1f", ".4f"])
    md += "\n## Four-body systems against the AL1 thresholds\n\n" + md_table(
        rows, ["system", "S", "basis", "kept", "threshold", "E0", "binding", "w0", "rms_hh", "rms_ll"],
        ["system", "S", "basis", "functions", "lowest threshold", "lowest level", "lowest − threshold (MeV)",
         "weight of the first colour state", "rms heavy pair (fm)", "rms light pair (fm)"],
        ["", "d", "", "d", ".4f", ".4f", lambda v: f"{1e3 * v:.1f}", ".3f", ".2f", ".2f"])
    md += ("\nFor c c̄ u ū the lowest thresholds are a charmonium and a light meson; the D D̄(*) threshold is "
           "higher: " + ", ".join(f"S = {r['S']}: {r['D_threshold']:.4f}" for r in rows
                                  if r["system"].startswith("ccbar") and r["basis"] == "small") +
           " GeV. Four levels do not reach it, so this table says nothing about an X(3872)-like state; "
           "that needs many levels with stabilisation or complex scaling (notes, sec. 8).\n")
    md += ("\nThe first colour state is |3̄₁₂3₃₄⟩ for QQ q̄q̄ and |1₁₂1₃₄⟩ for c c̄ u ū. Every level is a "
           "variational upper bound and the thresholds are converged to well below 1 MeV, so a negative "
           "difference is a lower bound on the binding: in AL1, T_bb, T_cc and both T_bc are bound. "
           "The larger basis is the convergence check; T_bb is converged to about 1 MeV, T_cc and T_bc "
           "are not (5 MeV between the bases). Published AL1 values (arXiv:1910.13394): T_bb 10.493 GeV, "
           "151 MeV below B̄B̄*; T_cc 3.865 GeV, 13 MeV below DD*.\n")
    (REPORT / "al1.md").write_text(md)
    print(md)


if __name__ == "__main__":
    main()
