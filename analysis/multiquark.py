#!/usr/bin/env python3
"""Baryons and all-heavy tetraquarks of the A/B models of the physical set,
from the parameters of their meson fits (no new parameter). Runs qgem_few.

For every A/B configuration of the physical set (results/main/<tag>.json):
  baryons     ccc (S = 3/2), bbb (3/2), ccb and bbc (1/2, 3/2)
  tetraquarks cc cbar cbar and bb bbar bbar (S = 0, 1, 2)
  thresholds  the model's own L = 0 mesons from the same engine (N = 2), so the
              binding E - E_threshold carries no model error of the mesons
and, for the representative A-apt-coff-smeared, every system again with a
larger basis (the convergence estimate). Mixed-flavour pairs use the B_c
interpolation rules: rule 0 central, rules 1-3 for the systematic (baryons).

Writes results/multiquark/<tag>.json and docs/report/multiquark.md.
Run: python3 analysis/multiquark.py [-j 2] [--only REGEX]
"""
import argparse
import json
import math
import os
import re
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import sweep  # noqa: E402
from common import REPORT, md_table, plain, write_csv  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
QF = Path(os.environ.get("QGEM_FEW", ROOT / "build" / "release" / "qgem_few"))
OUT = sweep.RES / "multiquark"
REP = "A-apt-coff-smeared"

BASIS = {3: ["--basis", "12,0.05,8", "--random", "300"],
         4: ["--basis", "6,0.08,6", "--rmax-cluster", "15", "--random", "200"],
         2: ["--basis", "30,0.02,25"]}
BASIS_BIG = {3: ["--basis", "16,0.03,10", "--random", "600"],
             4: ["--basis", "8,0.06,7", "--rmax-cluster", "20", "--random", "400"]}

BARYONS = [("ccc", 1.5), ("bbb", 1.5), ("ccb", 0.5), ("ccb", 1.5), ("bbc", 0.5), ("bbc", 1.5)]
TETRA = [("cccc", 0), ("cccc", 1), ("cccc", 2), ("bbbb", 0), ("bbbb", 1), ("bbbb", 2)]
# lowest S-wave two-meson threshold of each tetraquark spin (L = 0 mesons)
THRESH = {0: ("1S0", "1S0"), 1: ("1S0", "3S1"), 2: ("3S1", "3S1")}


def model_args(run):
    cfg = run["config"]
    a = ["--model", cfg["model"], "--running", cfg["running"], "--spin", cfg["spin"],
         "--lambda", str(cfg.get("lambda_qcd", 0.3)), "--gluon-mass", str(cfg.get("gluon_mass", 0.5))]
    for s in run["systems"]:
        f = {"ccbar": "c", "bbar": "b"}.get(s["system"])
        if not f:
            continue
        th = dict(zip(s["theta_names"], s["theta"]))
        a += ["--theta", f"{f}:{th['m1']!r},{th['alpha_s']!r},{th['b']!r},{th['c']!r},"
                         f"{th['sigma']!r},{th['mu_s']!r}"]
    return a


def qf(args):
    p = subprocess.run([str(QF), *args], capture_output=True, text=True)
    if p.returncode:
        raise RuntimeError(f"qgem_few {' '.join(args)}: {p.stderr.strip()}")
    return json.loads(p.stdout)


def jobs_for(tag, run):
    ma = model_args(run)
    jobs = []
    for f in "cb":
        for S in (0, 1):
            jobs.append((f"meson-{f}{f}-S{S}", ma + ["--particles", f"{f},{f}", "--S", str(S),
                                                    "--levels", "2"] + BASIS[2]))
    for name, S in BARYONS:
        rules = (0, 1, 2, 3) if len(set(name)) > 1 else (0,)
        for rule in rules:
            jobs.append((f"{name}-S{S}-rule{rule}",
                         ma + ["--particles", ",".join(name), "--S", str(S), "--rule", str(rule),
                               "--levels", "3"] + BASIS[3]))
        if tag == REP:
            jobs.append((f"{name}-S{S}-big", ma + ["--particles", ",".join(name), "--S", str(S),
                                                   "--levels", "3"] + BASIS_BIG[3]))
    for name, S in TETRA:
        jobs.append((f"{name}-S{S}", ma + ["--particles", ",".join(name), "--S", str(S),
                                           "--levels", "4"] + BASIS[4]))
        if tag == REP and S == 0:   # the larger four-body basis takes ~8 min a run
            jobs.append((f"{name}-S{S}-big", ma + ["--particles", ",".join(name), "--S", str(S),
                                                   "--levels", "4"] + BASIS_BIG[4]))
    return jobs


def run_tag(tag, n_jobs):
    js = OUT / f"{tag}.json"
    if js.exists():
        return json.loads(js.read_text())
    run = json.loads((sweep.RES / "main" / f"{tag}.json").read_text())
    jobs = jobs_for(tag, run)
    with ThreadPoolExecutor(n_jobs) as ex:
        res = dict(zip([j[0] for j in jobs], ex.map(lambda j: qf(j[1]), jobs)))
    out = {"tag": tag, "label": plain(tag), "results": res}
    OUT.mkdir(parents=True, exist_ok=True)
    js.write_text(json.dumps(out, indent=1))
    print(f"multiquark {tag}: {len(jobs)} runs", flush=True)
    return out


def summarise(all_runs):
    rows_b, rows_t = [], []
    for out in all_runs:
        r = out["results"]
        meson = {(f, S): r[f"meson-{f}{f}-S{S}"]["levels"][0]["M_GeV"] for f in "cb" for S in (0, 1)}
        row = {"tag": out["tag"], "label": out["label"]}
        for name, S in BARYONS:
            key = f"{name}-S{S}"
            m0 = r[f"{key}-rule0"]["levels"][0]["M_GeV"]
            row[key] = m0
            spread = [r[f"{key}-rule{k}"]["levels"][0]["M_GeV"] for k in (1, 2, 3)
                      if f"{key}-rule{k}" in r]
            row[key + "_interp"] = max((abs(x - m0) for x in spread), default=0.0)
            row[key + "_rms"] = r[f"{key}-rule0"]["levels"][0]["rms_fm"][0]
            if f"{key}-big" in r:
                row[key + "_conv"] = abs(r[f"{key}-big"]["levels"][0]["M_GeV"] - m0)
        rows_b.append(row)
        for name, S in TETRA:
            f = name[0]
            th = sum(meson[(f, 0 if s == "1S0" else 1)] for s in THRESH[S])
            lv = r[f"{name}-S{S}"]["levels"]
            rt = {"tag": out["tag"], "label": out["label"], "system": name, "S": S,
                  "threshold": th, "E0": lv[0]["M_GeV"], "binding": lv[0]["M_GeV"] - th,
                  "w_3bar3": lv[0]["colour_weight"][0], "rms12": lv[0]["rms_fm"][0],
                  "rms13": lv[0]["rms_fm"][1], "E1": lv[1]["M_GeV"] if len(lv) > 1 else math.nan}
            if f"{name}-S{S}-big" in r:
                rt["E0_big"] = r[f"{name}-S{S}-big"]["levels"][0]["M_GeV"]
            rows_t.append(rt)
    return rows_b, rows_t


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawTextHelpFormatter)
    ap.add_argument("-j", "--jobs", type=int, default=2)
    ap.add_argument("--only", default="")
    a = ap.parse_args()
    tags = [t for t in sweep.physical_set() if t[0] in "AB" and re.search(a.only, t)]
    tags.sort(key=lambda t: t != REP)
    all_runs = [run_tag(t, a.jobs) for t in tags]
    rows_b, rows_t = summarise(all_runs)
    write_csv("multiquark_baryons.csv", rows_b)
    write_csv("multiquark_tetraquarks.csv", rows_t)
    md = "# Baryons and all-heavy tetraquarks of Models A and B (v1.4.0)\n\n"
    md += ("Generated by `analysis/multiquark.py` with `qgem_few`. Every number is a prediction from the "
           "parameters of the meson fits of the same configuration (main sweep); no parameter is fitted "
           "to a baryon or a tetraquark. Masses in GeV; see `docs/notes/multiquark_gem_notes.pdf`.\n\n")
    md += "## Baryons (ground states)\n\n"
    md += md_table(rows_b, ["label"] + [f"{n}-S{S}" for n, S in BARYONS],
                   ["model"] + [f"{n} J={'3/2' if S == 1.5 else '1/2'}" for n, S in BARYONS],
                   [""] + [".4f"] * len(BARYONS))
    md += "\nInterpolation systematic of the mixed-flavour pairs (largest shift under rules 1–3, MeV):\n\n"
    md += md_table(rows_b, ["label"] + [f"{n}-S{S}_interp" for n, S in BARYONS if len(set(n)) > 1],
                   ["model"] + [f"{n} J={'3/2' if S == 1.5 else '1/2'}" for n, S in BARYONS if len(set(n)) > 1],
                   [""] + [lambda v: f"{1e3 * v:.1f}"] * 4)
    md += "\n## All-heavy tetraquarks: lowest level against the model's own threshold\n\n"
    md += md_table(rows_t, ["label", "system", "S", "threshold", "E0", "binding", "w_3bar3", "rms13", "E1"],
                   ["model", "system", "S", "threshold", "lowest level", "lowest − threshold (MeV)",
                    "weight 3̄3", "rms r_13 (fm)", "next level"],
                   ["", "", "d", ".4f", ".4f", lambda v: f"{1e3 * v:.1f}", ".3f", ".2f", ".4f"])
    (REPORT / "multiquark.md").write_text(md)
    print(md)


if __name__ == "__main__":
    main()
