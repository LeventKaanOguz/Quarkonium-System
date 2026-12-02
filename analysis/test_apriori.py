"""Checks of the a-priori declared mass error (sweep.apriori_floors, v1.3.0).

1. Closure: truncation residuals drawn with a known scatter sigma give back
   sigma (pooled Paule-Mandel equation, many models).
2. Exact limit: with negligible experimental errors the pooled floor is
   sqrt(sum R^2 / sum nu), the regression estimate RSS/nu.
3. No data residuals: shifting every PDG mass (and the model's fitted
   masses) leaves the declared floor unchanged, because it is built from the
   truncation residuals trunc_GeV and the PDG covariance only.

Run: python3 analysis/test_apriori.py (also registered with CTest)."""
import json
import math
import sys
import tempfile
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import sweep  # noqa: E402


def test_closure():
    rng = np.random.default_rng(20261202)
    sig = 0.012
    blocks = []
    for _ in range(400):
        n = 8
        V = np.diag(rng.uniform(1e-4, 2e-3, n) ** 2)
        R = rng.normal(0.0, 1.0, n) * np.sqrt(np.diag(V) + sig ** 2)
        blocks.append((R, V, np.ones(n), n))   # nu = n: R has no fitted part
    est = sweep.pooled_floor_of(blocks)
    assert abs(est / sig - 1) < 0.03, est


def test_regression_limit():
    rng = np.random.default_rng(7)
    blocks, ss, nu = [], 0.0, 0
    for k in range(5):
        R = rng.normal(0, 0.01, 6)
        blocks.append((R, 1e-18 * np.eye(6), np.ones(6), 4))   # sigma_exp = 1 neV
        ss += R @ R
        nu += 4
    assert abs(sweep.pooled_floor_of(blocks) / math.sqrt(ss / nu) - 1) < 1e-9


def test_no_data_residuals():
    """apriori_floors reads trunc_GeV and V_exp_GeV2 only: move the PDG and
    model masses and the floor must not move."""
    rng = np.random.default_rng(3)
    with tempfile.TemporaryDirectory() as d:
        res = Path(d)
        (res / "main").mkdir()
        tags = [f"A-m{k}" for k in range(12)]

        def write(shift):
            for t in tags:
                systems = []
                for sname in sweep.SYSTEMS:
                    n = 8
                    states = [{"label": f"s{i}", "in_fit": 1,
                               "pdg_GeV": 3.0 + 0.1 * i + shift,
                               "model_GeV": 3.0 + 0.1 * i + shift + rng.normal(0, 0.01),
                               "trunc_GeV": float(R), "floor_w": 1.0}
                              for i, R in enumerate(np.sin(np.arange(n) + hash(t) % 7) * 0.01)]
                    systems.append({"system": sname, "nu": 4, "states": states,
                                    "V_exp_GeV2": (np.eye(n) * 1e-7).tolist()})
                (res / "main" / f"{t}.json").write_text(json.dumps({"systems": systems}))

        old_res, old_ps = sweep.RES, sweep.physical_set
        sweep.RES, sweep.physical_set = res, (lambda: tags)
        try:
            write(0.0)
            a = sweep.apriori_floors()
            write(0.25)          # every measured and fitted mass moves by 250 MeV
            b = sweep.apriori_floors()
        finally:
            sweep.RES, sweep.physical_set = old_res, old_ps
        for s in sweep.SYSTEMS:
            assert a[s] > 0 and abs(a[s] - b[s]) < 1e-12, (a, b)


if __name__ == "__main__":
    for name, f in list(globals().items()):
        if name.startswith("test_") and callable(f):
            f()
            print("ok", name)
