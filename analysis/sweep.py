#!/usr/bin/env python3
"""Run qgem over every model configuration, in parallel.

Each run writes results/<sweep>/<tag>.json (machine-readable) and <tag>.txt
(the printed table). A run whose JSON exists is skipped, so an interrupted
sweep resumes where it stopped.

    python3 analysis/sweep.py all       # every sweep below, in order
    python3 analysis/sweep.py stop      # stop a running sweep (and its fits)

    lm      Levenberg-Marquardt, 9 starts
    minuit  Minuit2 Migrad from the default start, Hesse and Minos
    main    the final fits: seeded with the minima of lm and minuit for the
            configuration and the models nested in it; exact leave-one-out
            with the floor re-solved in every refit
    floor0  the conventional fit, PDG errors only (sigma_th = 0), physical set
    floor   common fixed floor (10 MeV): sensitivity of the same
    floor2  per-system declared mass error (Paule-Mandel pooled over the
            physical set): chi2/nu and p graded, AIC, AICc, BIC, evidence
    joint   c c-bar + b b-bar with one string tension b: universality, B_c
    joint2  the same with the flavour-independent coupling or smearing shared
    widths  masses and the measured annihilation widths fitted together
    cv      leave-multiplet-out, repeated 4-fold, learning curves
    stats   bootstrap, Bayesian posterior (floor marginalised) with posterior
            predictive checks, jackknife (the physical set and two contrasts)
    nested  basis convergence of every state on nested sizes 10 ... 145
    bopt    each model's own variational (r1, rmax)
    bgrid   the (r1, rmax) plane: level sum and fit
    shape   study: state-dependent floors (shapes from the reference model's
            <v^2>, <p^4>/8m^3, r_rms) on the physical set
    rel     study: semi-relativistic kinetic energy for A/B (running couplings)

    v1.2 sweeps (seeded with `main`, run after it):
    rep     the four representative models A-D again, with the B_c interpolation
            systematic (reproduces `main` to the last digit at tree level)
    oneloop Models A and B with constant coupling: tree level and the one-loop
            short-distance potential at mu_ref = 1, 2, 3 GeV (exact LOO)
    cx      the models A/B variants with a mixed real + complex-range basis
            (25 real + 6 complex ranges), against the real-range fits of `main`
    screen  screening mass as an optimization parameter: fitted per system,
            shared by c c-bar and b b-bar, and the profile over fixed values
    studies qgem_study runs (GI levels closure/exact, contact term, complex-range
            convergence), written to results/studies/

Set QGEM_PDG=path to read the PDG data from another SQLite file (the cut in
tests/data is enough for every state used).

lm and minuit come first, main reads them, and the rest read main. The qgem
binary is copied once per invocation (or taken from $QGEM_BIN), so rebuilding
during a sweep cannot affect it.
"""
import argparse
import itertools
import json
import math
import os
import re
import shutil
import signal
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
RES = ROOT / "results"
BUILT = ROOT / "build" / "release" / "qgem"
PIDDIR = RES

SYSTEMS = ("ccbar", "bbar")
# representative models: the best of each family and the notes' worked fit
REPRESENTATIVE = ["A-apt-coff-smeared", "A-frozen-coff-smeared",
                  "A-gi-coff-smeared", "A-const-coff-first", "B-gi-coff-smeared",
                  "C-gi-coff-s", "D-const-coff-s", "D-gi-coff-s"]
# degenerate contrasts for the error methods (the sigma0 parametrisation of GI)
CONTRASTS = ["D-gi-coff", "D-free-coff"]
BGRID_SET = ["A-apt-coff-smeared", "D-const-coff-s"]
# the best uniform-floor model: its per-state diagnostics define the floor
# shapes, frozen and shared by every model (one error model for all)
REFERENCE = "A-apt-coff-smeared"
SHAPES = ("v2", "p4", "r")


def configurations():
    """Every model the CLI allows: (tag, args)."""
    out = []
    for model, running, c, spin in itertools.product(
            "AB", ["const", "gi", "frozen", "apt"], ["off", "on"],
            ["none", "first", "smeared"]):
        out.append((f"{model}-{running}-c{c}-{spin}",
                    ["--model", model, "--running", running, "--c", c,
                     "--spin", spin]))
    for model, running, c in itertools.product("CD", ["const", "gi", "free"],
                                                ["off", "on"]):
        out.append((f"{model}-{running}-c{c}",
                    ["--model", model, "--running", running, "--c", c]))
    # screened models with the screening mass fitted
    for running, spin in itertools.product(["const", "gi", "frozen", "apt"],
                                           ["first", "smeared"]):
        out.append((f"B-{running}-coff-{spin}-fitmu",
                    ["--model", "B", "--running", running, "--spin", spin,
                     "--fit-mu-s"]))
    for running in ["const", "gi", "free"]:
        out.append((f"D-{running}-coff-fitmu",
                    ["--model", "D", "--running", running, "--fit-mu-s"]))
    # Modified GI: the smearing width enters only through
    # sigma12^2 = sigma0^2 (...) + s^2 (2 m1 m2 / (m1 + m2))^2, so within one
    # system sigma0 and s are degenerate. Fix sigma0 at its lower bound and fit
    # the slope s instead: identifiable parameters, and sigma12 may go below
    # 1.55 m, which the original parametrisation forbids.
    for tag, args in list(out):
        if tag[0] in "CD" and "-coff" in tag:
            out.append((tag + "-s", args + ["--fix", "sigma0=0.1", "--free", "s"]))
    return out


def physical_set():
    """c = 0, spin terms on, Fisher matrix not degenerate in either system
    (read from the main sweep)."""
    out = []
    for t, _ in configurations():
        js = RES / "main" / f"{t}.json"
        if not js.exists():
            continue
        r = json.loads(js.read_text())
        cfg = r["config"]
        conds = [(s.get("analysis", {}).get("condition") or math.inf)
                 for s in r["systems"] if s["system"] in ("ccbar", "bbar")]
        if (not cfg["c_free"] and cfg.get("spin") != "none" and conds
                and max(conds) < 1e10):
            out.append(t)
    return [t for t in out if not duplicate_fit(t, out)]


def duplicate_fit(tag, tags):
    """True if tag + '-s' is in `tags` and gives the same c c-bar and b b-bar
    fit. For equal masses sigma12^2 = sigma0^2 + s^2 m^2, so (sigma0 free,
    s = 1.55) and (sigma0 = 0.1, s free) coincide whenever the optimum has
    sigma12 > 1.55 m; the s form, which spans every sigma12 > 0.1 GeV, is kept.
    The B_c (unequal masses) still differs; it is not fitted."""
    if tag + "-s" not in tags:
        return False
    floors = []
    for t in (tag, tag + "-s"):
        r = json.loads((RES / "main" / f"{t}.json").read_text())
        floors.append([s.get("sigma_th_GeV", math.nan) for s in r["systems"]
                       if s["system"] in ("ccbar", "bbar")])
    return all(abs(a - b) <= 1e-5 * max(abs(a), abs(b)) for a, b in zip(*floors))


def nulls(tag):
    """The configurations nested in `tag` (one parameter or group fewer)."""
    if tag.endswith("-s"):                  # modified GI: same nesting
        return [n + "-s" for n in nulls(tag[:-2]) if "-coff" in n]
    out = []
    parts = tag.split("-")
    if "con" in parts:                      # additive constant c -> 0
        out.append("-".join("coff" if p == "con" else p for p in parts))
    if tag.endswith("-fitmu"):              # mu_s fixed, or mu_s -> 0 (A, C)
        base = tag[: -len("-fitmu")]
        out += [base, {"B": "A", "D": "C"}[base[0]] + base[1:]]
    if tag[0] in "CD" and "-free-" in tag:  # free GI amplitudes -> GI values
        out.append(tag.replace("-free-", "-gi-"))
    return out


def depth(tag):
    """0 for a configuration with no nested model, else 1 + the deepest null."""
    return 1 + max(map(depth, nulls(tag))) if nulls(tag) else 0


def seeds(tag, sources):
    """--start arguments: the minima stored in results/<source>/ for `tag` and
    for the models nested in it. A nested model's minimum is a point of the
    extended model, so starting there guarantees chi2(extended) <= chi2(null)."""
    args, seen = [], []
    family = [tag] + nulls(tag)
    if tag.endswith("-s"):                  # also the sigma0 parametrisation
        family += [tag[:-2]] + nulls(tag[:-2])
    for t in family:
        for source in sources:
            src, _, suffix = source.partition(":")   # "floor2:-ccbar"
            js = RES / src / f"{t}{suffix}.json"
            if not js.exists():
                continue
            for s in json.loads(js.read_text())["systems"]:
                an = s.get("analysis", {})
                if s.get("system") not in ("ccbar", "bbar") or "value" not in an:
                    continue
                kv = dict(zip(an["names"], an["value"]))
                if tag.endswith("-s") and "sigma0" in kv:
                    # same sigma12 with sigma0 -> 0.1: s' = sqrt(sigma12^2 - 0.01)/m
                    m = kv["m1"]
                    s12 = kv.pop("sigma0") ** 2 + (1.55 * m) ** 2
                    kv["s"] = math.sqrt(max(s12 - 0.01, 1e-6)) / m
                if "fitmu" in tag.split("-") and "mu_s" not in kv:
                    kv["mu_s"] = 1.2e-4     # B -> A, D -> C at the boundary
                if any(sy == s["system"] and kv.keys() == old.keys() and
                       all(abs(kv[k] - old[k]) <= 1e-3 * abs(old[k]) + 1e-9
                           for k in kv) for sy, old in seen):
                    continue                # the same minimum twice
                seen.append((s["system"], kv))
                args += ["--start", s["system"] + ":" +
                         ",".join(f"{k}={v:.10g}" for k, v in kv.items())]
    return args


def floor_shapes():
    """Relative floors w_i from the reference model, per system: proportional
    to <v^2>_i ("v2"), to the neglected kinetic term <p^4>_i/8m^3 ("p4") or to
    r_rms,i ("r"); normalised to mean w^2 = 1 over the fitted states, so that
    sigma_th stays the rms floor. Every state (fitted or not) gets a weight."""
    js = RES / "main" / f"{REFERENCE}.json"
    if not js.exists():
        return {}
    key = {"v2": "v2", "p4": "p4_term_GeV", "r": "r_rms_fm"}
    out = {sh: {} for sh in SHAPES}
    for s in json.loads(js.read_text())["systems"]:
        if s["system"] not in ("ccbar", "bbar"):
            continue
        for sh in SHAPES:
            raw = {x["label"]: x[key[sh]] for x in s["states"]}
            fit = [x[key[sh]] for x in s["states"] if x["in_fit"]]
            scale = math.sqrt(sum(v * v for v in fit) / len(fit))
            out[sh][s["system"]] = {k: v / scale for k, v in raw.items()}
    return out


def shape_args(shape):
    sh = floor_shapes().get(shape, {})
    return [a for sy, w in sh.items() for a in
            ("--floor-weights", sy + ":" + ",".join(f"{k}={v:.6g}"
                                                    for k, v in w.items()))]


def rel_configurations():
    """A/B with a running (smeared) coupling and spin terms, c = 0."""
    return [(t, a) for t, a in configurations()
            if t[0] in "AB" and t.split("-")[1] in ("gi", "frozen", "apt")
            and "-coff-" in t and t.split("-")[3] in ("first", "smeared")
            and not t.endswith("fitmu")]


def pooled_floors():
    """The declared theory error of the masses, per system (MeV): the
    Paule-Mandel random-effects estimator (Paule and Mandel 1982) pooled over
    the physical set, i.e. the sigma at which sum_m Delta_m^T (V_exp +
    sigma^2 W)^-1 Delta_m = sum_m nu_m over every model m of the set (at their
    fitted parameters). One error for all models, favouring none: the masses
    are graded by chi2/nu against it."""
    import numpy as np
    from scipy import optimize
    tags = physical_set()
    out = {}
    for sname in SYSTEMS:
        blocks, nu, skipped = [], 0, []
        for t in tags:
            r = json.loads((RES / "main" / f"{t}.json").read_text())
            s = next((x for x in r["systems"] if x["system"] == sname), None)
            if s is None or "V_exp_GeV2" not in s:
                skipped.append(t)
                continue
            fit = [x for x in s["states"] if x["in_fit"]]
            d = np.array([(x["model_GeV"] if x["model_GeV"] is not None else math.nan)
                          - x["pdg_GeV"] for x in fit])
            if not np.all(np.isfinite(d)):
                skipped.append(t)
                continue
            w = np.array([x.get("floor_w", 1.0) for x in fit])
            blocks.append((d, np.array(s["V_exp_GeV2"]), w))
            nu += s["nu"]
        if skipped:
            print(f"pooled floor ({sname}): left out {', '.join(skipped)}")
        if len(blocks) < 10:
            raise SystemExit(f"pooled floor ({sname}): only {len(blocks)} models")

        def f(sig):
            return sum(d @ np.linalg.solve(V + np.diag((sig * w) ** 2), d)
                       for d, V, w in blocks) - nu
        hi = 0.01
        while f(hi) > 0:
            hi *= 2
        out[sname] = 1e3 * optimize.brentq(f, 0.0, hi, xtol=1e-12)
    return out


def truncation_blocks(sname, tags=None):
    """(R, V_exp, w, nu) of every A/B model of the physical set in system
    `sname`: R_i = trunc_GeV, the part of the omitted kinetic term
    -<p^4>(1/8m1^3 + 1/8m2^3) that a refit of the model's own values cannot
    absorb (qgem's truncation test). R is built from the model's wave
    functions alone; no PDG residual enters it. Models C/D are relativized
    (no omitted p^4 term) and have none."""
    import numpy as np
    tags = tags if tags is not None else [t for t in physical_set() if t[0] in "AB"]
    out = []
    for t in tags:
        r = json.loads((RES / "main" / f"{t}.json").read_text())
        s = next((x for x in r["systems"] if x["system"] == sname), None)
        if s is None:
            continue
        fit = [x for x in s["states"] if x["in_fit"]]
        if not fit or any(x.get("trunc_GeV") is None for x in fit):
            continue
        out.append((np.array([x["trunc_GeV"] for x in fit]),
                    np.array(s["V_exp_GeV2"]),
                    np.array([x.get("floor_w", 1.0) for x in fit]), s["nu"]))
    return out


def pooled_floor_of(blocks, target=None):
    """sigma (GeV) solving sum_m R_m^T (V_m + sigma^2 W_m)^-1 R_m = target
    (default sum_m nu_m): the Paule-Mandel equation pooled over the blocks.
    0 if the left side is below the target at sigma = 0."""
    import numpy as np
    from scipy import optimize
    target = sum(b[3] for b in blocks) if target is None else target

    def f(sig):
        return sum(R @ np.linalg.solve(V + np.diag((sig * w) ** 2), R)
                   for R, V, w, _ in blocks) - target
    if f(0.0) <= 0:
        return 0.0
    hi = 0.01
    while f(hi) > 0:
        hi *= 2
    return optimize.brentq(f, 0.0, hi, xtol=1e-12)


def apriori_floors(intervals=False):
    """The declared theory error of the masses from v1.3.0 on (MeV), per
    system: the size of the first omitted relativistic term that the models
    cannot absorb, pooled over the A/B models of the physical set,

        sum_m R_m^T (V_exp,m + sigma^2 I)^-1 R_m = sum_m nu_m,

    with R_m the truncation residuals of model m (truncation_blocks). It is
    fixed by the physics the Hamiltonians leave out, not by the PDG
    residuals, so the Pearson mass test at this error is an absolute test
    (chi^2/nu is not 1 by construction) and costs no degree of freedom.
    With intervals=True also the 68 % Q-profile interval of each value
    (chi^2 of the pooled R between the 84th and 16th percentiles of
    chi^2_nu): {"ccbar": (value, lo, hi), ...}."""
    from scipy.stats import chi2
    out = {}
    for sname in SYSTEMS:
        blocks = truncation_blocks(sname)
        if len(blocks) < 10:
            raise SystemExit(f"a-priori floor ({sname}): only {len(blocks)} models "
                             "with a truncation test (run the main sweep first)")
        nu = sum(b[3] for b in blocks)
        val = 1e3 * pooled_floor_of(blocks)
        if intervals:
            lo = 1e3 * pooled_floor_of(blocks, chi2.ppf(0.84, nu))
            hi = 1e3 * pooled_floor_of(blocks, chi2.ppf(0.16, nu))
            out[sname] = (val, lo, hi)
        else:
            out[sname] = val
    return out


# the declared error and its sensitivity band: sweep name -> scale factor
APRIORI_SCALES = {"apriori": 1.0, "apriori_half": 0.5, "apriori_double": 2.0}


def apriori_jobs(scale):
    fl = apriori_floors()
    return [(f"{t}-{sy}", a + ["--systems", sy, "--floor", f"{scale * fl[sy]:.6g}"] +
             restarts(t, 4, 0) + seeds(t, ["main", f"floor2:-{sy}"]))
            for t, a in _cfg() if t in physical_set() for sy in SYSTEMS]


def joint_shared(tag):
    """Flavour-independent parameters beyond b, where the model has one: the
    normalisation of a running NR coupling (alpha_s(r) is one function of r)
    and the GI smearing slope s. None for constant couplings."""
    fam, run = tag[0], tag.split("-")[1]
    if fam in "AB" and run in ("apt", "frozen", "gi"):
        return "b,alpha_s"
    if fam in "CD" and tag.endswith("-s"):
        return "b,s"
    return None


def restarts(tag, nr, gi):
    return ["--multistart", str(gi if tag[0] in "CD" else nr)]


def stats_args(tag):
    """Bootstrap/MCMC sizes: a relativized fit costs ~100x more."""
    if tag[0] in "CD":
        return ["--bootstrap", "100", "--mcmc", "1500", "--threads", "8", "--loo"]
    return ["--bootstrap", "400", "--mcmc", "6000", "--threads", "4", "--loo"]


def _cfg():
    return configurations()


SWEEPS = {
    "lm": lambda: [(t, a + ["--multistart", "8"]) for t, a in _cfg()],
    "minuit": lambda: [(t, a + ["--fitter", "minuit2", "--minuit-check"])
                       for t, a in _cfg()],
    "main": lambda: [(t, a + restarts(t, 8, 3) + ["--loo", "--wf-band"] +
                      seeds(t, ["lm", "minuit"])) for t, a in _cfg()],
    # the conventional fit: PDG errors only (sigma_th = 0), physical set
    "floor0": lambda: [(t, a + ["--floor", "0"] + restarts(t, 4, 0) +
                        seeds(t, ["main"])) for t, a in _cfg() if t in physical_set()],
    "floor": lambda: [(t, a + ["--floor", "10"] + restarts(t, 4, 0) +
                       seeds(t, ["main"])) for t, a in _cfg()],
    "floor2": lambda: (lambda fl: [
        (f"{t}-{sy}", a + ["--systems", sy, "--floor", f"{fl[sy]:.6g}"] +
         restarts(t, 4, 0) + seeds(t, ["main", f"floor2:-{sy}"]))
        for t, a in _cfg() for sy in SYSTEMS])(pooled_floors()),
    "joint": lambda: [(t, a + ["--shared", "b"] + restarts(t, 0, 0) +
                       seeds(t, ["main"])) for t, a in _cfg() if t in physical_set()],
    "widths": lambda: [(t, a + ["--fit-widths"] + restarts(t, 0, 0) + seeds(t, ["main"]))
                       for t, a in _cfg() if t in physical_set()],
    "joint2": lambda: [(t, a + ["--shared", joint_shared(t)] + restarts(t, 0, 0) +
                        seeds(t, ["main"])) for t, a in _cfg()
                       if t in physical_set() and joint_shared(t)],
    "cv": lambda: [(t, a + ["--lmo", "--kfold", "4", "--learning-curve"] +
                    restarts(t, 0, 0) + seeds(t, ["main"])) for t, a in _cfg()],
    "stats": lambda: (lambda keep: [(t, a + stats_args(t) + seeds(t, ["main"]))
                                    for t, a in _cfg() if t in keep])(
        set(physical_set() + CONTRASTS)),
    "nested": lambda: [(t, a + ["--nested-check", "0.1"] + restarts(t, 0, 0) +
                        seeds(t, ["main"])) for t, a in _cfg()],
    "bopt": lambda: [(t, a + ["--optimize-basis"] + restarts(t, 0, 0) +
                      seeds(t, ["main"])) for t, a in _cfg() if t in REPRESENTATIVE],
    "bgrid": lambda: [(f"{t}-r{r1}-R{rm}", a + ["--basis", f"37,{r1},{rm}"] +
                       restarts(t, 0, 0) + seeds(t, ["main"]))
                      for t, a in _cfg() if t in BGRID_SET
                      for r1 in (0.01, 0.02, 0.05, 0.1, 0.2)
                      for rm in (8, 15, 30, 60, 120)],
    "shape": lambda: [(f"{t}-{sh}", a + shape_args(sh) + restarts(t, 4, 0) +
                       ["--loo", "--lmo"] + seeds(t, ["main"]))
                      for t, a in _cfg() if t in physical_set()
                      for sh in SHAPES],
    "rel": lambda: [(f"{t}-rel", a + ["--kinetic", "rel"] + restarts(t, 8, 0) +
                     ["--loo", "--lmo", "--nested-check", "0.1"] +
                     seeds(t, ["main"])) for t, a in rel_configurations()],
}
REP4 = ["A-const-coff-first", "B-apt-coff-first", "C-const-coff-s", "D-gi-coff-s"]
CX_SET0 = ["A-const-coff-first", "B-apt-coff-first", "A-apt-coff-smeared",
           "B-const-coff-smeared"]      # the first four, run in v1.2.0
# every configuration of Models A and B (C/D have real-range relativistic matrices only)
_all = [t for t, a in configurations() if t[0] in "AB" and t not in CX_SET0]
# physical-set-like variants first (c fixed at zero, spin terms present, mu_s fixed), then the degenerate ones (c free, no spin, mu_s fitted)
_phys = lambda t: "-coff-" in t and not t.endswith("fitmu") and not t.endswith("-none")
CX_SET = CX_SET0 + [t for t in _all if _phys(t)] + [t for t in _all if not _phys(t)]
CX_ARGS = ["--basis", "25,0.05,15", "--complex", "6,0.8,15,0.5"]
SCREEN_SET = ["B-apt-coff-first", "D-gi-coff-s"]
MU_GRID = (0.02, 0.05, 0.1, 0.2, 0.3, 0.5)


def _args_of(tag):
    return dict(configurations())[tag]


def oneloop_jobs():
    out = []
    for t in ("A-const-coff-first", "B-const-coff-first"):
        a = _args_of(t)
        sd = seeds(t, ["main"])
        out.append((f"{t}-tree", a + ["--multistart", "20", "--loo"] + sd))
        for mu in (1.0, 2.0, 3.0):
            out.append((f"{t}-ol{mu:g}", a + ["--one-loop", "--mu-ref", f"{mu:g}",
                                              "--multistart", "20", "--loo"] + sd))
    return out


def screen_jobs():
    out = []
    for t in SCREEN_SET:
        a = _args_of(t)
        sd = seeds(t, ["main"])
        out.append((f"{t}-fit", a + ["--fit-mu-s"] + sd + restarts(t, 8, 3)))
        out.append((f"{t}-shared", a + ["--fit-mu-s", "--shared", "mu_s"] + sd +
                    restarts(t, 8, 3)))
        for mu in MU_GRID:
            out.append((f"{t}-mu{mu:g}", a + ["--mu-s", f"{mu:g}"] + sd +
                        restarts(t, 4, 2)))
    return out


SWEEPS.update({
    # v1.3.0: the physical set refitted at the a-priori declared error, and at
    # half and twice it (the sensitivity band of the mass test)
    **{name: (lambda sc: (lambda: apriori_jobs(sc)))(sc)
       for name, sc in APRIORI_SCALES.items()},
    "rep": lambda: [(t, _args_of(t) + restarts(t, 8, 3) + ["--loo"] +
                     seeds(t, ["main"])) for t in REP4],
    "oneloop": oneloop_jobs,
    "cx": lambda: [(f"{t}-cx", _args_of(t) + CX_ARGS + seeds(t, ["main"]))
                   for t in CX_SET],
    "screen": screen_jobs,
})
ORDER = ["lm", "minuit", "main", "floor0", "floor", "floor2", "joint", "joint2",
         "widths", "cv", "stats", "nested", "bopt", "bgrid", "shape", "rel",
         "rep", "oneloop", "cx", "screen", "studies",
         "apriori", "apriori_half", "apriori_double"]


def run_one(qgem, sweep, tag, args):
    d = RES / sweep
    js, txt = d / f"{tag}.json", d / f"{tag}.txt"
    if js.exists():
        return tag, "cached", 0.0
    t0 = time.time()
    extra = ["--pdg", os.environ["QGEM_PDG"]] if os.environ.get("QGEM_PDG") else []
    p = subprocess.run([str(qgem), *args, *extra, "--out", str(js),
                        "--log", str(txt.with_suffix(".log"))],
                       capture_output=True, text=True)
    txt.write_text(p.stdout + ("\n# stderr:\n" + p.stderr if p.stderr else ""))
    return tag, "ok" if p.returncode == 0 else f"FAILED ({p.returncode})", \
        time.time() - t0


def jobs_of(sweep, only):
    jobs = [j for j in SWEEPS[sweep]() if re.search(only, j[0])]
    # qgem defaults to Minuit2 in a ROOT build; every sweep except `minuit`
    # uses seeded Levenberg-Marquardt explicitly
    if sweep != "minuit":
        jobs = [(t, ["--fitter", "lm"] + args) for t, args in jobs]
    return sorted(jobs, key=lambda j: j[0][0] not in "CD")  # slow ones first


STUDIES = [
    ("gi-levels-closure", ["gi-levels"]),
    ("gi-levels-exact", ["gi-levels", "--sandwich", "exact"]),
    ("complex-levels", ["complex-levels"]),
] + [(f"contact-r0-sigma{sg}", ["contact-r0", "--sigma", sg])
     for sg in ("0.8", "1.13", "2.0", "3.0")]


def run_studies(n_jobs):
    """qgem_study runs: results/studies/<name>.txt (everything printed)."""
    study = Path(os.environ.get("QGEM_STUDY", BUILT.with_name("qgem_study")))
    d = RES / "studies"
    d.mkdir(parents=True, exist_ok=True)
    for name, args in STUDIES:
        out = d / f"{name}.txt"
        if out.exists():
            print(f"studies {name:30s} cached", flush=True)
            continue
        t0 = time.time()
        p = subprocess.run([str(study), *args], capture_output=True, text=True)
        out.write_text("# qgem_study " + " ".join(args) + "\n" + p.stdout +
                       ("\n# stderr:\n" + p.stderr if p.stderr else ""))
        print(f"studies {name:30s} {'ok' if p.returncode == 0 else 'FAILED'} "
              f"{time.time() - t0:7.1f}s", flush=True)


def run_sweep(qgem, sweep, n_jobs, only=""):
    if sweep == "studies":
        return run_studies(n_jobs)
    (RES / sweep).mkdir(parents=True, exist_ok=True)
    jobs = jobs_of(sweep, only)
    if sweep == "floor2":
        # seeds include floor2 results of the nested models: run by depth, and
        # rebuild the job list (it reads those seeds) for every wave
        base = {t for t, _ in configurations()}
        level = lambda t: depth(next(b for b in base if t.startswith(b + "-")
                                     and t[len(b) + 1:] in SYSTEMS))
        waves = [[t for t, _ in jobs if level(t) == d] for d in range(4)]
    else:
        waves = [[t for t, _ in jobs]]
    done, total = 0, len(jobs)
    for wave in waves:
        if not wave:
            continue
        current = dict(jobs_of(sweep, only))
        with ThreadPoolExecutor(n_jobs) as ex:
            futs = [ex.submit(run_one, qgem, sweep, t, current[t]) for t in wave]
            for f in as_completed(futs):
                done += 1
                tag, status, dt = f.result()
                print(f"{sweep:7s} [{done:3d}/{total}] {tag:34s} {status:10s} "
                      f"{dt:7.1f}s", flush=True)


def stop():
    """Stop every running sweep invocation (and its fits)."""
    files = sorted(PIDDIR.glob("sweep*.pid"))
    if not files:
        sys.exit("no sweep is running")
    for f in files:
        pgid = int(f.read_text())
        try:
            os.killpg(pgid, signal.SIGTERM)
            print(f"stopped {f.name} (process group {pgid})")
        except ProcessLookupError:
            print(f"{f.name}: had already finished")
        f.unlink(missing_ok=True)


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawTextHelpFormatter)
    ap.add_argument("sweep", choices=ORDER + ["all", "stop"])
    ap.add_argument("-j", "--jobs", type=int, default=max(1, os.cpu_count() - 2))
    ap.add_argument("--only", default="",
                    help="regular expression: run only matching tags")
    a = ap.parse_args()
    if a.sweep == "stop":
        return stop()
    pidfile = PIDDIR / f"sweep-{a.sweep}.pid"
    if pidfile.exists():
        sys.exit(f"`sweep.py {a.sweep}` is already running "
                 f"(pid {pidfile.read_text().strip()}); `sweep.py stop` first")
    src = Path(os.environ.get("QGEM_BIN", BUILT))
    if not src.exists():
        sys.exit(f"build first: {src} not found")
    RES.mkdir(exist_ok=True)
    if os.getpgrp() != os.getpid():    # own process group: `stop` ends it
        try:                           # (already a leader under setsid)
            os.setpgrp()
        except PermissionError:
            pass
    pidfile.write_text(str(os.getpgrp()))
    qgem = RES / f".qgem-{os.getpid()}"
    shutil.copy2(src, qgem)            # frozen for the whole invocation
    try:
        for sweep in (ORDER if a.sweep == "all" else [a.sweep]):
            run_sweep(qgem, sweep, a.jobs, a.only)
    finally:
        qgem.unlink(missing_ok=True)
        pidfile.unlink(missing_ok=True)


if __name__ == "__main__":
    main()
