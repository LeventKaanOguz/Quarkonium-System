# P0c: one engine in C++ (plan and progress)

Goal (PLAN.md): one model layer, the two-body GEM and the N-body correlated-Gaussian solver behind one system layer,
one command line, one C ABI with bindings, the Python analysis ported to C++, run record v2, parity with v1.4.

## Increments, each merged only with green CI

| | Content | Release | |
|---|---|---|---|
| 1 | Model layer (fitted A/B and AL1, AL2, AP1, AP2) for 2–4 bodies; request interface (`docs/API.md`); `libqs` + `qs.h`; C++, Python, Julia, Wolfram bindings; `qs run` | v1.5.0 | [x] |
| 2 | Statistics of the analysis (`model_selection.py`, `selection.py`, the declared errors of `sweep.py`) in C++, checked against the Python results | v1.6.0 | [x] |
| 3 | Sweep runner in C++ (replaces `sweep.py`), resumable, one JSON per run | v1.7.0 | [x] |
| 4 | Run record v2 and the report columns (state, J^PC, data, pull, σ_th, σ_PM, convergence flag); tables and figures | v1.8.0 | [x] |
| 5 | One `qs` command line absorbing `qgem`, `qgem_few`, `qgem_study`; remove the Python analysis | v2.0.0 | [x] |
| 6 | N = 5 in the correlated-Gaussian engine (PLAN.md: numerics for N = 2–5) | | [ ] |

## Decisions taken in increment 1

- The old command lines (`qgem`, `qgem_few`, `qgem_study`) and the Python analysis keep working until their
  replacements reach parity; nothing is removed before.
- A published potential is written once, as radial terms (`few/system.hpp`): the two-body code (`PairModel`, every
  partial wave) and the N-body code integrate the same list, and the tests require them to agree.
- AL1 and AP1 reproduce the published meson masses to about 1 MeV.
- AP2: two sources print different κ′ and λ. κ′ = 1.8993, λ = 0.3978 (arXiv:0710.1790) give m_π = 138 MeV and
  m_ρ = 770 MeV; κ′ = 1.8093, λ = 0.3972 (arXiv:2602.11744) give 168 and 764 MeV. The former are used. Still to be
  compared with B. Silvestre-Brac, Few-Body Syst. 20, 1 (1996).
- "AL1N": no source found that defines it; not implemented.

## Increment 2

`src/analysis`: `statistics` (the functions of `model_selection.py`; Shapiro-Wilk and the beta and normal
distributions without scipy), `records` (records, configurations, physical set, declared errors) and `selection`.
`qs selection` on the records of the v1.4 sweep gives `docs/report/data/selection.csv` byte for byte; the declared
errors agree with `analysis/apriori.py` (the test fixture `tests/data/selection` is cut from those records). The
Python scripts stay until the report and the sweeps are ported (increments 3-5).

## Increment 3

`src/analysis/sweeps`, `qs sweep`. Parity: the job lists of all 24 sweeps (1065 command lines, seeds included) equal
those of `analysis/sweep.py` on the records of the v1.4 sweep; `tests/data/selection/jobs` keeps three of them. One
difference: a failed `studies` run is kept as `<tag>.failed`, so that it is run again (Python marked it as done).

## Increment 4

`qs report`, `qs multiquark`, `qs al1` (`src/analysis`) and the figures (`src/root/figures.cpp`, built with ROOT).

- Parity on the records of the v1.4 sweep: the CSVs and `tables.md` agree with the Python output except for the label
  "fit mu_s" (was "fitmu_s"), the sign of the unconstrained eigenvectors (largest component positive), large integer
  values printed with `%.6g` and the round-off of the largest norm error. 20 of the 21 figures are identical pixel for
  pixel; `ranking_floor` differs in that label. The test `ReportParity` compares a cut of those records
  (`tests/data/report`) with the Python output.
- Run record 2 adds `jpc`, `floor_mode`, `sigma_pm_GeV` and `converged` (`docs/API.md`). At a declared error σ_PM
  costs one more iterated fit. B_c has neither σ_PM nor a flag (it is predicted from the two fits).
- σ_th in the table of states is the truncation error pooled over the A and B models of the physical set, the one the
  a-priori sweep fits at; a fit whose model omits no p⁴ term (C, D) has no truncation error of its own.
- Not changed: a fit that fails outright still writes no system (PLAN.md asks to keep and flag every fit; P3).

## Increment 5

`qs fit`, `qs few` and `qs study` (`src/apps`) replace `qgem`, `qgem_few` and `qgem_study`; the options are
unchanged. The sweeps and the multiquark runs start `qs` again with these commands (the sweeps from a copy of the
binary kept beside the results). `analysis/` is removed; its checks are GoogleTest cases (`test_statistics`,
`test_selection`, `test_apriori`, `test_sd_sign`). The Python binding and `examples/` stay. `docs/report/` is the
report of v1.4 and is not regenerated.

## Open

- C, D for N > 2 (ROADMAP M42) and L > 0 for N > 2 (M43).
- The fitted models' two-body spin-orbit and tensor terms have no N-body counterpart yet.
