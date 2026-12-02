#!/usr/bin/env python3
"""Baryons and all-heavy tetraquarks of the A/B models of the physical set,
from the parameters of their meson fits (no new parameter). Runs qgem_few.

For every A/B configuration of the physical set (results/main/<tag>.json):
  baryons     ccc (S = 3/2), bbb (3/2), ccb and bbc (1/2, 3/2)
  tetraquarks cc cbar cbar and bb bbar bbar (S = 0, 1, 2)
  thresholds  the model's own L = 0 mesons from the same engine (N = 2), so the
              binding E - E_threshold carries no model error of the mesons
and, for the representative A-apt-coff-smeared, every system again with a
larger basis (the convergence estimate) and the S = 0 tetraquarks with the range
of the meson-meson coordinate stretched from 8 to 60 fm (stabilisation: a bound
state does not move, the lowest level of a two-meson continuum falls towards the
threshold). Mixed-flavour pairs use the B_c
interpolation rules: rule 0 central, rules 1-3 for the systematic (baryons).

Writes results/multiquark/<tag>.json, results/multiquark/stabilisation.json
and docs/report/multiquark.md.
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

STAB_R = (8, 15, 30, 60)   # rmax of the meson-meson coordinate (fm), standard basis otherwise
# Brown, Detmold, Meinel, Orginos, PRD 90, 094507 (2014), Table XVIII (MeV; stat, syst)
LATTICE = {"ccc-S1.5": (4796, 8, 18), "ccb-S0.5": (8007, 9, 20), "ccb-S1.5": (8037, 9, 20),
           "bbc-S0.5": (11195, 8, 20), "bbc-S1.5": (11229, 8, 20), "bbb-S1.5": (14366, 9, 20)}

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


def stabilisation(rep_out, n_jobs):
    """The S = 0 tetraquarks of the representative model with the range of the
    meson-meson coordinate stretched (--rmax-cluster); everything else fixed."""
    js = OUT / "stabilisation.json"
    out = json.loads(js.read_text()) if js.exists() else {"tag": REP, "R_fm": list(STAB_R), "results": {}}
    res = out["results"]
    run = json.loads((sweep.RES / "main" / f"{REP}.json").read_text())
    ma = model_args(run)
    i = BASIS[4].index("--rmax-cluster")
    base = BASIS[4][:i] + BASIS[4][i + 2:]
    jobs = []
    for name in ("cccc", "bbbb"):
        for R in STAB_R:
            if R != 15:
                jobs.append((f"{name}-S0-R{R}", ma + ["--particles", ",".join(name), "--S", "0",
                                                     "--levels", "4"] + base + ["--rmax-cluster", str(R)]))
        # the meson in the geometric set of the four-body basis: the threshold that
        # basis can reach, two free mesons each described as well as it allows
        jobs.append((f"meson-{name[0] * 2}-S0-basis4", ma + ["--particles", f"{name[0]},{name[0]}", "--S", "0",
                                                             "--levels", "1"] + base[:2]))
    jobs = [j for j in jobs if j[0] not in res]
    with ThreadPoolExecutor(n_jobs) as ex:
        res.update(zip([j[0] for j in jobs], ex.map(lambda j: qf(j[1]), jobs)))
    for name in ("cccc", "bbbb"):
        res[f"{name}-S0-R15"] = rep_out["results"][f"{name}-S0"]
    js.write_text(json.dumps(out, indent=1))
    if jobs:
        print(f"multiquark stabilisation: {len(jobs)} runs", flush=True)
    return out


def stab_rows(stab, rows_t):
    th = {r["system"]: r["threshold"] for r in rows_t if r["tag"] == REP and r["S"] == 0}
    out = []
    for name in ("cccc", "bbbb"):
        th4 = 2 * stab["results"][f"meson-{name[0] * 2}-S0-basis4"]["levels"][0]["M_GeV"]
        for R in STAB_R:
            lv = stab["results"][f"{name}-S0-R{R}"]["levels"]
            out.append({"system": name, "R_fm": R, "threshold": th[name], "threshold_basis4": th4,
                        "E0": lv[0]["M_GeV"], "E1": lv[1]["M_GeV"],
                        "d0": lv[0]["M_GeV"] - th[name], "d1": lv[1]["M_GeV"] - th[name],
                        "d0_basis4": lv[0]["M_GeV"] - th4,
                        "w_3bar3": lv[0]["colour_weight"][0], "rms13": lv[0]["rms_fm"][1]})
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


READING = """\
* Baryons. No parameter is fitted to a baryon; the masses follow from each model's own charmonium and
  bottomonium parameters with the pairwise colour factor −2/3 of the meson one (Casimir scaling). The
  15 models spread over 15–27 MeV for a given state. Against the one lattice calculation that covers
  all six states, the median is within the lattice error for bbb and ccb, about one lattice error
  (20 MeV) above it for ccc and one lattice error below it for bbc. The mixed-flavour states carry in
  addition the interpolation systematic of the cb pair (13–44 MeV, depending on the model), as large as
  or larger than the spread of the models. The basis is converged to better than 0.01 MeV.
* Tetraquarks. In every model and spin the lowest level lies above the model's own lowest S-wave
  two-meson threshold, its colour weight in |3̄3⟩ is within 0.003 of 1/3, the weight of two colour-singlet mesons
  (Fierz), and as the range R of the meson-meson coordinate grows its rms size grows with R while its
  energy above twice the meson of the same basis falls like 1/R² (about a factor 4 per doubling, to
  +0.3 MeV for cc c̄c̄ and +0.1 MeV for bb b̄b̄ at 60 fm): the kinetic energy of two free mesons in a
  box. The remaining gap to the model's threshold is the error of the meson inside the four-body
  basis, and it shrinks with the larger basis. It is the lowest level of the discretised two-meson
  continuum, not a bound state: the models bind no cc c̄c̄ or bb b̄b̄ state below threshold, in line
  with lattice NRQCD for bb b̄b̄
  (Hughes, Eichten, Davies, Phys. Rev. D 97, 054505 (2018)). Resonances above threshold (as the
  structures in the J/ψ-pair spectrum) are not bound-state problems; the complex scaling of the engine
  is validated but its basis is not yet large enough to resolve them (the notes, §complex scaling).
"""


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawTextHelpFormatter)
    ap.add_argument("-j", "--jobs", type=int, default=2)
    ap.add_argument("--only", default="")
    a = ap.parse_args()
    tags = [t for t in sweep.physical_set() if t[0] in "AB" and re.search(a.only, t)]
    tags.sort(key=lambda t: t != REP)
    all_runs = [run_tag(t, a.jobs) for t in tags]
    rows_b, rows_t = summarise(all_runs)
    write_csv("multiquark_baryons.csv", rows_b, fmt=".9g")
    write_csv("multiquark_tetraquarks.csv", rows_t, fmt=".9g")
    rep = next((o for o in all_runs if o["tag"] == REP), None)
    rows_s = stab_rows(stabilisation(rep, a.jobs), rows_t) if rep else []
    if rows_s:
        write_csv("multiquark_stabilisation.csv", rows_s, fmt=".9g")
    md = "# Baryons and all-heavy tetraquarks of Models A and B (v1.4.0)\n\n"
    md += ("Generated by `analysis/multiquark.py` with `qgem_few`. Every number is a prediction from the "
           "parameters of the meson fits of the same configuration (main sweep); no parameter is fitted "
           "to a baryon or a tetraquark. Masses in GeV; derivations in the multiquark notes (v1.4.0: docs/notes/multiquark_gem_notes.pdf).\n\n")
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
    # lattice comparison over the ensemble
    md += "\n## Baryons against lattice QCD\n\n"
    md += ("Lattice: Brown, Detmold, Meinel, Orginos, Phys. Rev. D 90, 094507 (2014), Table XVIII "
           "(continuum limit, physical pion mass). The difference is the ensemble median minus the lattice "
           "value; the lattice error is its statistical and systematic errors in quadrature.\n\n")
    lat_rows = []
    for name, S in BARYONS:
        key = f"{name}-S{S}"
        v = sorted(1e3 * r[key] for r in rows_b)
        med = v[len(v) // 2]
        L, st, sy = LATTICE[key]
        lat_rows.append({"key": f"{name} J={'3/2' if S == 1.5 else '1/2'}", "lat": f"{L}({st})({sy})",
                         "med": med, "lo": v[0], "hi": v[-1], "d": med - L, "err": math.hypot(st, sy)})
    md += md_table(lat_rows, ["key", "lat", "med", "lo", "hi", "d", "err"],
                   ["baryon", "lattice (MeV)", "median, 15 models", "lowest", "highest",
                    "median − lattice", "lattice error"],
                   ["", "", ".0f", ".0f", ".0f", "+.0f", ".0f"])
    if rows_s:
        md += "\n## Is the lowest tetraquark level a bound state? Stabilisation\n\n"
        md += ("Representative model, S = 0, standard basis with the range of the meson-meson coordinate "
               "stretched. A bound state stays where it is; the levels of a discretised two-meson continuum "
               "fall as the range grows, the lowest towards two free mesons as well as the basis describes "
               "them. That limit is not the threshold of the 30-function meson solver but twice the meson "
               "computed in the geometric set of the four-body basis (6 functions, 0.08–6 fm): "
               "the last column.\n\n")
        md += md_table(rows_s, ["system", "R_fm", "E0", "d0", "d1", "w_3bar3", "rms13", "d0_basis4"],
                       ["system", "range (fm)", "lowest level", "lowest − threshold (MeV)",
                        "next − threshold (MeV)", "weight 3̄3", "rms r_13 (fm)",
                        "lowest − threshold in the same basis (MeV)"],
                       ["", "d", ".4f", lambda v: f"{1e3 * v:+.1f}", lambda v: f"{1e3 * v:+.1f}",
                        ".3f", ".2f", lambda v: f"{1e3 * v:+.1f}"])
    md += "\n## Reading\n\n"
    md += READING
    (REPORT / "multiquark.md").write_text(md)
    print(md)


if __name__ == "__main__":
    main()
