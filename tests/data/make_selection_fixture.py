#!/usr/bin/env python3
"""Cut the records of the model-selection parity test (tests/test_selection.cpp)
out of the results of a sweep: for the main, nested and floor2 runs of the
candidates of the physical set, only the keys the rule reads.

    python3 tests/data/make_selection_fixture.py results tests/data/selection

tests/data/selection/expected.csv is docs/report/data/selection.csv, written by
the Python rule of v1.4 from the same records.
"""
import json
import sys
from pathlib import Path

STATE = ("label", "n", "pdg_GeV", "model_GeV", "in_fit", "v2", "floor_w", "trunc_GeV")
ANALYSIS = ("names", "value", "sigma", "condition", "nested", "decay_benchmark")
WIDTH = ("label", "process", "pdg_keV", "pdg_err_keV", "in_fit", "nlo_keV",
         "nlo_band_lo_keV", "nlo_band_hi_keV", "nlo_err_par_keV", "v2")
SYSTEM = ("system", "sigma_th_GeV", "chi2", "n_free", "nu", "theta")


def cut(run, full):
    out = {"config": {k: run["config"][k] for k in ("c_free", "spin") if k in run["config"]},
           "systems": []}
    for s in run["systems"]:
        if s.get("system") not in ("ccbar", "bbar"):
            continue
        t = {k: s[k] for k in SYSTEM if k in s}
        a = {k: s["analysis"][k] for k in ANALYSIS if k in s.get("analysis", {})}
        if "nested" in a:
            a["nested"] = {"chosen": a["nested"].get("chosen")}
        t["analysis"] = a
        if full:
            t["states"] = [{k: x[k] for k in STATE if k in x} |
                           ({"wavefunction": {"nodes": x["wavefunction"]["nodes"]}}
                            if x.get("wavefunction") else {}) for x in s["states"]]
            t["widths"] = [{k: w[k] for k in WIDTH if k in w} for w in s.get("widths", [])]
            for k in ("pred_cov_GeV2", "V_exp_GeV2"):
                if k in s:
                    t[k] = s[k]
        else:
            t["states"] = []
        out["systems"].append(t)
    return out


def main(results, out):
    results, out = Path(results), Path(out)
    tags = []
    for f in sorted((results / "main").glob("*.json")):
        r = json.loads(f.read_text())
        c = r["config"]
        conds = [s.get("analysis", {}).get("condition") or float("inf")
                 for s in r["systems"] if s["system"] in ("ccbar", "bbar")]
        if not c["c_free"] and c.get("spin") != "none" and conds and max(conds) < 1e10:
            tags.append(f.stem)
    runs = [("main", t, True) for t in tags] + [("nested", t, False) for t in tags] + \
        [("floor2", f"{t}-{s}", True) for t in tags for s in ("ccbar", "bbar")]
    size = 0
    for sweep, name, full in runs:
        src = results / sweep / f"{name}.json"
        if not src.exists():
            continue
        dst = out / sweep / f"{name}.json"
        dst.parent.mkdir(parents=True, exist_ok=True)
        dst.write_text(json.dumps(cut(json.loads(src.read_text()), full),
                                  separators=(",", ":"), allow_nan=False) + "\n")
        size += dst.stat().st_size
    print(f"{len(tags)} candidates, {size / 1e3:.0f} kB")


if __name__ == "__main__":
    main(*sys.argv[1:3])
