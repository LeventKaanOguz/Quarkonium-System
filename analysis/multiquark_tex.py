#!/usr/bin/env python3
"""LaTeX tables of the multiquark notes from the analysis CSVs (no number is
typed by hand). Reads docs/report/data/multiquark_baryons.csv,
multiquark_tetraquarks.csv and al1_four_body.csv; writes
docs/notes/tables/mq_*.tex, which multiquark_gem_notes.tex inputs.
Run after analysis/multiquark.py and analysis/al1_light.py."""
import csv
import math
import statistics
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "docs" / "report" / "data"
OUT = ROOT / "docs" / "notes" / "tables"
BAR = [("ccc-S1.5", r"$\Omega_{ccc}$ ($\frac32^+$)"), ("bbb-S1.5", r"$\Omega_{bbb}$ ($\frac32^+$)"),
       ("ccb-S0.5", r"$\Omega_{ccb}$ ($\frac12^+$)"), ("ccb-S1.5", r"$\Omega_{ccb}$ ($\frac32^+$)"),
       ("bbc-S0.5", r"$\Omega_{bbc}$ ($\frac12^+$)"), ("bbc-S1.5", r"$\Omega_{bbc}$ ($\frac32^+$)")]


def rows(name):
    with open(DATA / name, newline="") as f:
        return list(csv.DictReader(f))


def tex_label(lab):
    return lab.replace(" ", "~")


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    b = rows("multiquark_baryons.csv")
    # per-baryon summary over the 15 models: median, range, interpolation systematic, convergence
    lines = []
    for key, name in BAR:
        v = [float(r[key]) for r in b]
        interp = [float(r[key + "_interp"]) for r in b if r.get(key + "_interp")]
        conv = [float(r[key + "_conv"]) for r in b if r.get(key + "_conv")]
        lines.append(" & ".join([
            name, f"{statistics.median(v):.3f}", f"{min(v):.3f}--{max(v):.3f}",
            f"{1e3 * max(interp):.0f}" if any(interp) else "--",
            (f"{1e3 * max(conv):.2f}" if max(conv) >= 5e-6 else "$<0.01$") if conv else "--"]) + r" \\")
    (OUT / "mq_baryons.tex").write_text("\n".join(lines) + "\n")
    # per-model table of the two flavour-pure baryons
    lines = [" & ".join([tex_label(r["label"]), f"{float(r['ccc-S1.5']):.4f}", f"{float(r['bbb-S1.5']):.4f}",
                         f"{float(r['ccb-S0.5']):.4f}", f"{float(r['bbc-S0.5']):.4f}"]) + r" \\" for r in b]
    (OUT / "mq_baryons_models.tex").write_text("\n".join(lines) + "\n")

    # against lattice QCD (Brown, Detmold, Meinel, Orginos 2014, Table XVIII)
    lat = {"ccc-S1.5": (4796, 8, 18), "ccb-S0.5": (8007, 9, 20), "ccb-S1.5": (8037, 9, 20),
           "bbc-S0.5": (11195, 8, 20), "bbc-S1.5": (11229, 8, 20), "bbb-S1.5": (14366, 9, 20)}
    lines = []
    for key, name in BAR:
        v = [1e3 * float(r[key]) for r in b]
        L, st, sy = lat[key]
        m = statistics.median(v)
        lines.append(" & ".join([name, f"${L}({st})({sy})$", f"{m:.0f}", f"{min(v):.0f}--{max(v):.0f}",
                                 f"${m - L:+.0f}$", f"{math.hypot(st, sy):.0f}"]) + r" \\")
    (OUT / "mq_lattice.tex").write_text("\n".join(lines) + "\n")

    t = rows("multiquark_tetraquarks.csv")
    lines = []
    for sysname, sym in (("cccc", r"$cc\bar c\bar c$"), ("bbbb", r"$bb\bar b\bar b$")):
        for S in ("0", "1", "2"):
            rr = [r for r in t if r["system"] == sysname and r["S"] == S]
            d = [1e3 * float(r["binding"]) for r in rr]
            w = [float(r["w_3bar3"]) for r in rr]
            big = [1e3 * (float(r["E0_big"]) - float(r["threshold"])) for r in rr if r.get("E0_big")]
            lines.append(" & ".join([sym, S, f"${min(d):+.1f}$ to ${max(d):+.1f}$",
                                     f"${big[0]:+.1f}$" if big else "--",
                                     f"{min(w):.3f}" if f"{min(w):.3f}" == f"{max(w):.3f}"
                                     else f"{min(w):.3f}--{max(w):.3f}"]) + r" \\")
    (OUT / "mq_tetraquarks.tex").write_text("\n".join(lines) + "\n")

    st_rows = rows("multiquark_stabilisation.csv") if (DATA / "multiquark_stabilisation.csv").exists() else []
    lines = []
    for r in st_rows:
        sym = {"cccc": r"$cc\bar c\bar c$", "bbbb": r"$bb\bar b\bar b$"}[r["system"]]
        lines.append(" & ".join([sym, r["R_fm"], f"{float(r['E0']):.4f}", f"${1e3 * float(r['d0']):+.1f}$",
                                 f"${1e3 * float(r['d1']):+.1f}$", f"{float(r['w_3bar3']):.3f}",
                                 f"{float(r['rms13']):.2f}", f"${1e3 * float(r['d0_basis4']):+.1f}$"]) + r" \\")
    (OUT / "mq_stab.tex").write_text("\n".join(lines) + "\n")

    a = rows("al1_four_body.csv")
    lines = []
    for r in a:
        name = {"T_cc": r"$T_{cc}$", "T_bb": r"$T_{bb}$", "T_bc": r"$T_{bc}$"}.get(r["system"], r"$c\bar cu\bar u$")
        lines.append(" & ".join([name, r["S"], r["basis"], r["kept"], f"{float(r['threshold']):.4f}",
                                 f"{float(r['E0']):.4f}", f"${1e3 * float(r['binding']):+.1f}$"]) + r" \\")
    (OUT / "mq_al1.tex").write_text("\n".join(lines) + "\n")
    print("written:", *sorted(p.name for p in OUT.glob("mq_*.tex")))


if __name__ == "__main__":
    main()
