# Changelog

All notable changes are listed here. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/), the commits follow
[Conventional Commits](https://www.conventionalcommits.org/en/v1.0.0/), and the versions follow
[Semantic Versioning](https://semver.org/spec/v2.0.0.html): the public interface is the `qs` command
line (until v1.x: `qgem`) and its JSON output.

## [Unreleased]

### Added

- `qs few --select N` (and the `select` keys of the `system` task): stochastic variational selection of `N`
  correlated Gaussians for the lowest level (Kukulin and Krasnopol'sky; Varga and Suzuki). Candidates, fully
  correlated or products in random Jacobi trees, are scored through the Schur complement of the bordered
  Hamiltonian; the enlarged problem is solved from scratch, so every level stays a variational upper bound. Options
  `--select-pool`, `--select-take`, `--select-range`, `--select-seed`. Derivation in `docs/physics/few-body.md`.

### Changed

- The matrix assembly of the few-body `solve()` moved into `few/assembly`, shared with the selection.
- Report: the four-body ranges are in GeV⁻¹, not fm; the CSV column `R_fm` is now `R_GeVinv`. AL1 is described as a
  fit to meson masses.

### Fixed

- The build failed at the CMake generate step with the ROOT package of Arch-based systems (ROOT 6.42 built with
  liburing), whose `ROOT::RIO` lists `uring::uring` without defining it. The target is now defined from the system
  liburing; without one, ROOT is dropped in `AUTO` mode and an error is raised in `ON` mode.

### Documented

- The selection targets the lowest level only, and the neighbours of earlier winners may leave the range window
  (`docs/physics/few-body.md`, `--select-range`).
- README: the results are given at the declared error of v1.3.0 (15.9 and 3.32 MeV; best compromise B frozen
  smeared), and the fit set of b b̄ is the 13 S- and P-wave states (Υ₂(1D) and χ_b1,2(3P), below the threshold, are
  predicted).

## [2.2.0] - 2026-12-03

Documentation and packaging.

### Added

- A documentation site built from `docs/` (getting started, tutorials, command reference, the physics with
  derivations, a walkthrough of how the code was written, validation).
- `cmake --install`: `qs`, `libqs` with `qs.h`, the CMake package `QuarkoniumSystem` and the pkg-config file `qs`,
  the Python, Julia and Wolfram bindings, the state files and the PDG extract; `cpack` archives;
  `examples/consumer`; `scripts/install-smoke.sh`, run by the CI.
- `QS_ROOT`: the directory that holds `config/`, if not the source tree or the installation.
- A workflow that drafts a GitHub release, with notes and archives, when a version tag is pushed.
- `docs/report/states.md` and `data/states.csv`: every state of every model.

### Changed

- `docs/report` regenerated from a full rerun of every sweep with version 2; the comparison with the version 1
  archives is in `docs/P0c.md`.

### Fixed

- The report listed Minos errors of a one-start Minuit2 run that had ended in another minimum than the fit
  (B APT, b b̄); they are now blank.
- `qs fit --help` gave a wrong default for `--basis`; `--help` of the other commands printed an error.

## [2.1.0] - 2026-12-03

Sixth increment of the v2 engine: five bodies.

### Added

- **few**: L = 0 correlated Gaussians for the pentaquark q q q q q̄ (`qs few`, task `system`): the three colour
  singlets, spin 1/2, 3/2 and 5/2, the Pauli principle among identical quarks, Jacobi sets of baryon + meson and
  quark-pair + quark-pair + antiquark form; `FewBodyProblem::max_dim` refuses a basis too large for the dense solver.
  Validated against exact answers; no convergence study yet.

### Changed

- **few**: the colour weights of a level are the expectation values of the singlet projectors averaged over the
  exchange group; unchanged for two to four bodies.

## [2.0.0] - 2026-12-03

Fifth increment of the v2 engine: one command line, all in C++.

### Changed

- **Breaking**: the programs `qgem`, `qgem_few` and `qgem_study` are the commands `qs fit`, `qs few` and
  `qs study` of the one program `qs`; their options are unchanged. A log written with `--log` and a study output now
  start with `# qs fit` and `# qs study`. The shared library is `libqs.so.2`.
- `scripts/run.sh` starts `qs sweep`, `qs multiquark` and `qs al1`.

### Removed

- The Python analysis (`analysis/`), replaced by `qs sweep`, `qs selection`, `qs report`, `qs multiquark` and
  `qs al1`; it needed numpy, scipy and PyROOT. Its checks are GoogleTest cases. The Python binding and the examples
  stay.

## [1.8.0] - 2026-12-03

Fourth increment of the v2 engine: the report and the multiquark runs in C++, and run record 2.

### Added

- **apps**, **analysis**: `qs report <results>` (the tables of `analyze.py`, `tables.py`, `validity.py` and
  `apriori.py`), `qs multiquark` and `qs al1` (`multiquark.py`, `al1_light.py`, `multiquark_tex.py`).
- **root**: the 21 figures of the report and the ROOT file of the sweep in C++, built when CERN ROOT is found. On the
  records of the v1.4 sweep, 20 figures match the Python ones pixel for pixel; `ranking_floor` differs in one label.
- **report**: run record 2 (`config.record`): `jpc` of every state; `floor_mode`, `sigma_pm_GeV` and `converged` of
  every fitted system. Version 1 records are still read.
- **analysis**: `states.md` and `data/states.csv`: every state with J^PC, datum, model, σ_th, σ_PM, the pull at each
  and the convergence flag.

### Changed

- On the records of the v1.4 sweep the CSVs of `qs report` agree with the committed ones except for the label
  "fit mu_s" (was "fitmu_s"), the sign of two eigenvectors (largest component now positive), the printing of large
  integer values and round-off.

## [1.7.0] - 2026-12-03

Third increment of the v2 engine: the sweep runner in C++.

### Added

- **analysis**, **apps** (`src/analysis/sweeps`): `qs sweep <name|all|stop>` with `--results`, `--jobs`, `--only`,
  `--pdg` and `--list`; the 24 sweeps of `analysis/sweep.py`, resumable (a run whose JSON exists is skipped), with
  the same seeds. On the records of the v1.4 sweep all 1065 jobs have the command lines of the Python runner.

## [1.6.0] - 2026-12-03

Second increment of the v2 engine: the model-selection statistics in C++.

### Added

- **analysis** (`src/analysis`): information criteria and Laplace evidence, predictive and stacking weights, model
  averaging, Holm and Benjamini-Hochberg, the exact runs test, Shapiro-Wilk, Kendall's tau, the severity grading
  (`statistics`); the run records, the physical set and the Paule-Mandel and a-priori mass errors (`records`); the
  model-selection rule (`selection`).
- **api**, **apps**: task `selection` and `qs selection <results>`. On the records of the v1.4 sweep it reproduces
  `docs/report/data/selection.csv` byte for byte (test `Selection.ReproducesTheTableOfThePythonRule`).

### Changed

- The sanitizer build compiles with `-O1`, and CTest runs four tests at a time.
- The PDG subset of the tests also holds D, D*, B and B*.

## [1.5.0] - 2026-12-03

First increment of the v2 engine (`docs/P0c.md`): one model layer for two to four bodies and one request interface
for every language. Nothing of v1.4 is removed and no v1.4 number changes.

### Added

- **api** (`src/api`, `docs/API.md`): requests and results as JSON objects (own strict parser, no dependency); tasks
  `potential`, `spectrum` (two bodies, every partial wave), `system` (2–4 bodies), `fit` (the `qgem` run); every
  answer carries its request.
- **libqs** (`src/capi/qs.h`): C interface, `qs_run` plus typed calls; the `qs` command line (`qs run`).
- **bindings**: C++, Python (ctypes), Julia (`ccall`) and Wolfram (`ForeignFunctionLoad`), none with physics of its own.
- **models**: the potentials AL2, AP1 and AP2 of Semay and Silvestre-Brac beside AL1, written once as radial terms and
  used by the two-body code (`PairModel`) and the N-body code (new terms e^{−μr}/r and e^{−βr² − μr}, with complex
  scaling). AL1 and AP1 reproduce the published meson masses to about 1 MeV. For AP2, κ′ = 1.8993 and λ = 0.3978
  (arXiv:0710.1790) are used: they give m_π = 138 MeV, the other printed set 168 MeV.
- **few**: `standard_problem`, the one construction of identical particles and rearrangement channels; `qgem_few
  --potential al2|ap1|ap2`.

## [1.4.0] - 2026-12-02

Baryons and tetraquarks: an N-body Gaussian expansion (N = 2–4) with the derivations, and the first predictions of
the fitted models for three- and four-quark systems.

### Added

- **few** (`src/few`): Jacobi coordinates of N particles of any masses (K- and H-type sets); L = 0 correlated
  Gaussians exp(−ξᵀAξ/2) with the closed-form overlap, kinetic energy, pair averages (every pair potential reduces to a
  one-dimensional Gaussian average of the two-body potential) and single-particle momentum averages; Hiyama
  rearrangement channels plus a reproducible set of fully correlated Gaussians (the l = 0 channel functions alone stall
  at 1.2·10⁻⁴ a.u. for Ps⁻, see the notes); ranges scaled with the reduced mass of each coordinate (`--mass-scale`);
  colour singlets of q q̄, qqq, QQq̄q̄ and QQ̄qq̄ from explicit tensors and spin states from Clebsch–Gordan
  coefficients, with λᵢ·λⱼ and σᵢ·σⱼ from Gell-Mann and Pauli matrices; the (anti)symmetriser per group of
  exchangeable particles (identical fermions, or an isospin-0 pair); colour weights and orbit-averaged rms radii of
  every level; complex scaling r → r e^{iθ} for resonances (`--csm`).
- **few**: Models A/B for N quarks: every pair carries the meson potential of the model with −3/16 λᵢ·λⱼ (L = 0:
  central and smeared contact terms), with the parameters of the meson fits (mixed-flavour pairs by the B_c
  interpolation rules, rules 1–3 for the systematic); the AL1 potential of Semay and Silvestre-Brac for systems with
  light quarks, which the quarkonium fits cannot fix.
- **apps**: `qgem_few` (one JSON object per run).
- **analysis**: `multiquark.py` (baryons QQQ′ and all-heavy tetraquarks of the 15 A/B models of the physical set, with
  the model's own thresholds from the same engine) and `al1_light.py` (doubly heavy baryons, T_cc, T_bb, T_bc and
  c c̄ u ū in AL1); `docs/report/multiquark.md`, `docs/report/al1.md`.
- **docs**: `docs/notes/multiquark_gem_notes.tex` (and PDF), the derivations: Jacobi coordinates, correlated Gaussians,
  colour from Casimirs and explicit tensors, spin, the Pauli principle, the N-body Hamiltonians and what in them is a
  model choice, thresholds and complex scaling, light quarks, the test ladder; `docs/audit/multiquark_checks.wl`, the
  Wolfram Language checks of every boxed formula.
- **analysis**: `multiquark_tex.py` (the LaTeX tables of the notes from the CSVs); the stabilisation runs and the
  lattice comparison in `multiquark.py`.
- **tests** (`tests/test_few.cpp`, 20): harmonic forces exact for unequal masses (energy and rms radii); Ps⁻
  (−0.262005070232980 a.u., Frolov) to 4·10⁻⁷ a.u. from above; Ps₂ (−0.516003790415 a.u.) bound and 1.5·10⁻³ a.u. from
  above; N = 2 equals the meson solver of qgem to 10⁻⁸ GeV (constant and GI couplings, ¹S₀ and ³S₁); the colour and spin
  tables and sum rules; the Pauli principle; separated clusters give the threshold; AL1 mesons within 1 MeV of the
  published table; complex scaling (free motion turns by exactly −2θ, the three-body oscillator and confined mesons of
  Models A and B do not move).

### Results (every number from the logged runs; no parameter fitted to a baryon or a tetraquark)

- **Triply heavy baryons** (`docs/report/multiquark.md`): over the 15 A/B models the medians are Ω_ccc 4.818,
  Ω_bbb 14.364, Ω_ccb 7.997 (½⁺) and 8.028 (3⁄2⁺), Ω_bbc 11.173 and 11.209 GeV; the models spread over 15–27 MeV per
  state, the interpolation rule of the cb pair adds 13–44 MeV for the mixed states, and the larger basis moves none by
  0.01 MeV. Against lattice QCD (Brown, Detmold, Meinel, Orginos 2014) the medians are within the lattice error for
  Ω_bbb and Ω_ccb, about one lattice error (20 MeV) above for Ω_ccc and below for Ω_bbc.
- **All-heavy tetraquarks**: cc c̄c̄ and bb b̄b̄ (S = 0, 1, 2) are not bound in any model. The lowest level lies
  8–20 MeV above the model's own threshold, carries the colour weight 1/3 of two colour-singlet mesons and falls with the
  basis; a stabilisation test (range of the meson–meson coordinate 8 → 60 fm) shows the 1/R² approach of two free
  mesons to the threshold of the same basis (+0.3 and +0.1 MeV at 60 fm). Consistent with lattice NRQCD for bb b̄b̄.
- **AL1** (`docs/report/al1.md`): the mesons within 1 MeV of the published table; T_bb bound by at least 140 MeV
  (151 MeV published), converged to about 1 MeV; T_cc bound by at least 6.9 MeV (13 MeV published) and T_bc by at
  least 18–20 MeV, neither converged; c c̄ u ū: continuum states of η_c π, J/ψ π, J/ψ ρ.

### Changed

- Tests: the four few-body tests with hundreds of correlated Gaussians carry the CTest label `heavy`, which the `asan`
  preset leaves out (they take tens of minutes unoptimised; every few-body code path still runs under the sanitizers,
  and the heavy ones were run once under ASan for this release, clean).
- `analysis/common.write_csv` takes the float format; the multiquark and AL1 tables keep nine digits so that the LaTeX
  tables round once.

### Limitations (stated in the notes)

- Models C and D for N > 2 need the momentum-factor matrices in the N-body basis (v1.5); the pairwise confinement
  underestimates the Y-shaped string by up to 13 %; only L = 0.
- Complex scaling is validated, but with real-range Gaussians the rotated cc c̄c̄ spectrum is not yet converged, so no
  resonance (e.g. the J/ψ-pair structures) is claimed; T_cc and T_bc in AL1 need a larger basis.
- Light-quark systems use AL1; the quarkonium fits fix no light-quark parameter.

## [1.3.0] - 2026-12-02

The declared theory error of the masses is now fixed by the physics the models omit, not by their residuals.

### Changed

- **stats**: the declared mass error (one per system for all models; the mass grade, the AIC of the selection rule
  and the tolerance of gate 2(f)) is the truncation floor: the unabsorbed part R of the first omitted relativistic
  term −⟨p⁴⟩(1/8m₁³ + 1/8m₂³), from qgem's truncation test, pooled over the 15 A/B models of the physical set,
  Σ_m R_mᵀ(V_exp,m + σ²)⁻¹R_m = Σ_m ν_m (`sweep.apriori_floors`): c c̄ **15.91 MeV** (68 %: 14.64–17.58), b b̄
  **3.32 MeV** (3.09–3.60). Up to v1.2.0 it was the Paule–Mandel value pooled over the PDG residuals of the same
  models (13.30 and 3.87 MeV), whose ensemble χ²/ν is 1 by construction, so the mass grade ranked a model against
  the ensemble and not against the data. The change was made after those results were seen; both verdicts are
  reported (`docs/EXPLANATION.md` §7b, REPORT note on v1.3.0, `docs/report/apriori.md`).
- **analysis**: `sweep.apriori_floors` (unused until now, a single reference model) pools over the A/B models and
  gives the Q-profile interval; `selection.py` documents both declared errors.

### Added

- **analysis**: sweeps `apriori`, `apriori_half` and `apriori_double` (the physical set at 1×, ½× and 2× the declared
  error; 114 fits, all converged, archived as `results-archive/results-v1.3.0-apriori.tar.gz`) and
  `analysis/apriori.py` (no ROOT), which writes `docs/report/apriori.md` and the selection at each scale in the
  columns of `selection.csv`. Result: ensemble χ²/ν 0.70 (c c̄) and 1.30 (b b̄); 3 / 16 / 19 of 19 models pass the
  mass tests at ½× / 1× / 2×; no model passes both gates at 1× (three at 2×); the best compromise is B frozen smeared
  (1.96σ), with B APT smeared (2.08σ) and B APT (2.19σ, the v1.1–v1.2 best compromise) within 0.25σ.
- **tests**: `analysis/test_apriori.py` (CTest `analysis_apriori`): closure on synthetic truncation residuals, the
  RSS/ν limit, and invariance of the declared error when every PDG and model mass is shifted.
- **docs**: `docs/audit/AUDIT.md`, the v1.3.0 audit log (statistics, formulas, widths, numerics, open items), and
  `docs/audit/smearing_formulas.wl`, the Wolfram Language checks of the smeared-potential formulas of the paper
  (symbolic for r̃, r̃′ and erf(σr)/r; 30–40 digits for the smeared screened exponential and its derivative).

## [1.2.0] - 2026-11-18

### Added

- **examples**: `medium_dissociation.py`, an application of the stored wave functions (JSON of `results/`): the screening
  mass μ* at which each S and P state of a Model A (constant coupling) fit dissolves in the Debye-screened potential
  V_T = −C_F α_s e^{−μr}/r + (b/μ)(1 − e^{−μr}), at first order in the vacuum wave function (a variational lower bound
  of μ*) and from a new Gaussian diagonalization. `test_medium_dissociation.py` checks the Coulomb levels, the Yukawa
  critical screening (1.1906, converged from below: 1.1778/1.1856/1.1888 for r_max = 120/300/800 GeV⁻¹) and the
  variational bound. Result for the paper's representative: μ* = 0.82 GeV (J/ψ), 0.37 (ψ(2S)), 0.35 (χ_c1), and 1.56
  (Υ(1S)), 0.65 (Υ(2S)), 0.59 (χ_b1(1P)), 0.43 (Υ(3S)); `results/medium`, archived in `results-v1.2.0.tar.gz`.
- **me**: complex-range Gaussians (`--complex n,rho1,rhomax,omega`, pairs of real functions Re/Im of
  r^l exp(−η(1+iω)r²)) now also work for the smeared and screened potentials of Models A and B: the
  analytic matrix elements fall back to numerical quadrature of the same radial integrals when a basis function
  has a complex range (`analytic.cpp`). The relativistic matrices of Models C/D and the one-loop logarithm are
  real-range only. Test `ComplexRange.SmearedAndScreenedModelsAgreeWithTheRealRangeBasis`.
  `qgem_study complex-levels`: Model A levels of the ³S₁ and ³P₂ channels against a variational reference for real
  and mixed bases at equal numbers of real functions. At 48 real functions the 9th and 10th ³S₁ levels are off by
  9.6 and 35 MeV with the real basis and by 0.03 and 0.27 MeV with 24 real + 12 complex. Fits with 25 real + 6
  complex Gaussians reproduce the real-basis fits (floors identical, levels ≤ 0.0095 MeV).
  The `cx` sweep now covers every configuration of Models A and B (56 fits; `analysis/sweep.py cx`, physical-set-like
  variants first). All 112 fits converged. For the 15 A/B configurations of the physical set the floors change by at
  most 89 eV and the levels by at most 9.7 keV (median 0.19 keV). Over all 56 the median is 0.09 keV; outside the physical
  set (degenerate Fisher matrix) the maximum is 4.3 MeV (A, APT coupling, c free, first-order spin terms,
  b b̄: only η_b(1S) and η_b(2S) move, by 4.3 and 1.9 MeV, with the parameters unchanged and the smearing width run to
  infinity, i.e. a pure contact term; next largest 0.16 MeV). c free with no spin terms moves along the exactly flat
  m₁+m₂+c direction. Not tested: which of the two bases is closer to the exact |ψ(0)|² there. Archive:
  `results-archive/results-v1.2.0-cx56.tar.gz`.
- **apps**: `qgem --mu-s GeV|fit` and `--log FILE`. `--mu-s fit` fits the screening mass of Models B/D (as
  `--fit-mu-s`); `--shared mu_s` shares it between c c̄ and b b̄; `--log` copies everything printed to a file, after
  a `# qgem <args>` line.
- **analysis**: `sweep.py rep oneloop cx screen studies` (v1.2 runs, seeded from the v1.1.0 minima, a `.log` per run)
  and `summarize_v12.py` (writes `results/v1.2-summary.md`). Result of `screen`: Model B prefers μ_s → 0 in both
  systems (profile rises monotonically; shared 0.000 ± 0.049 GeV); Model D gives μ_s(b b̄) = 0.144 ± 0.016 GeV and
  μ_s(c c̄) → 0 (± 0.19), compatible with a shared 0.142 ± 0.016 GeV (Δχ² = 2.17, P = 0.14). Floors of fits with
  μ_s free are not comparable with fixed-μ_s ones (ν is smaller by one).
  The four representatives rerun with this version reproduce v1.1.0 to 5·10⁻⁸ (relative, parameters) and
  1.3·10⁻⁵ MeV (masses); the 80 configurations of the v1.1.0 sweep were not rerun. 113 tests pass.
- **me/models**: closure-free evaluation of the Godfrey–Isgur f(p) W(r) f(p) sandwiches, `qgem --gi-sandwich
  exact` (`GIModelOptions::exact_sandwich`). Every basis function is Hankel-transformed once, χₙ(r) =
  √(2/π) ∫ p² j_l(pr) f(p) R̃ₙ(p) dp, and ⟨fWf⟩ = ∫ r² χₘ W χₙ dr is integrated on a Gauss–Legendre grid, so the
  matrix is exact for the basis (a rigorous variational bound, no closure in the orthonormal basis). It applies to
  the Coulomb, contact, tensor and spin–orbit sandwiches. Slow (≈ 100 s against 0.2 s for the table below).
  Result at the published BGS (m_c = 1.628) and GM (m_b = 4.977) parameters (`qgem_study gi-levels`): the four
  lowest levels of every channel up to L = 3 move by ≤ 0.03 MeV, the median level by 0.01 MeV; the closure is not
  the origin of the difference to the published S waves (Sec. 7 of the paper). Test
  `GI.ExactSandwichesAgreeWithClosureForTheLowLyingLevels`.
- **apps**: `qgem_study`, small reproducible studies that evaluate a model without a fit: `gi-levels` (GI spectrum at
  given parameters, closure or exact), `contact-r0` (|R(0)|² of the 1S and 2S states with the contact term outside
  and inside H, as a function of the smearing σ).
- **models**: the one-loop short-distance static potential for Models A/B with constant coupling,
  `qgem --one-loop [--mu-ref GeV]` (`NRModelOptions::one_loop_nf`, `one_loop_mu`):
  V = −(C_F α_s/r)[1 + (α_s/4π)(a₁ + 2β₀γ_E + 2β₀ ln μr)], a₁ = 31/3 − 10 n_f/9, β₀ = 11 − 2n_f/3, n_f = 3 for
  c c̄ (and the B_c) and 4 for b b̄. The spin–orbit and tensor terms follow from the same potential (first order,
  `--spin first`): V′/r → κ[(1 + c₀ − c₁) + c₁ ln r]/r³, V′/r − V″ → κ[3(1 + c₀) − 4c₁ + 3c₁ ln r]/r³. The new
  matrix elements ⟨rᵏ ln r⟩ are analytic (digamma). Tests: levels against the independent finite-difference
  solver, the W matrix of ³P₂ against quadrature with numerical derivatives, Feynman–Hellmann gradients. The
  one-loop spin–spin (contact) correction is not included. α_s is the coupling at μ_ref (default 1 GeV); the fits
  depend on it (see the paper, Sec. 6), 2–3 GeV is the sensible range.
- **report**: the B_c prediction carries an interpolation systematic, the largest shift of the mass under three
  alternative interpolation rules (linear in the reduced mass, in its logarithm, in its inverse) of the parameters
  between the c c̄ and b b̄ fits; the JSON has `sigma_interp_GeV`, and the pull of the B_c includes it.

## [1.1.0] - 2026-11-17

### Fixed

- **obs**: the S–D mixed leptonic width had the D-wave amplitude with the wrong sign. In the Condon–Shortley
  convention of the code (⟨³D₁|S₁₂|³S₁⟩ = +√8) the amplitude is A = R_S(0) − 5R″_D(0)/(2√2 m²); the code had a
  plus sign, which is correct only for the opposite D-wave phase (⟨S|S₁₂|D⟩ = −√8). The sign was derived from the
  Dirac current expansion and checked four independent ways (`analysis/test_sd_sign.py`, CTest
  `analysis_sd_sign`; `tests/test_observables.cpp`). It changes Γ_ee of J/ψ, ψ(2S), ψ(3770), … and Υ(nS) in the
  12 physical-set models with S–D mixing in H (smeared A/B, all C/D); first-order A/B and every mass are
  unchanged. Example: Γ_ee(J/ψ), C const (s free), 5.57 → 6.34 keV; Γ_ee(ψ(3770)) 0.39 → 0.35 keV.
- **analysis**: `refresh_widths.py` recomputes the stored `widths` and `decay_benchmark` blocks of those models
  from a fixed-floor, fixed-start refit and writes them only if the refit reproduces the stored χ² and θ. All 48
  system fits matched. Gate 1, the selection and the REPORT numbers were recomputed (no model passes; the best
  compromise is still B APT). Then the same refresh was run on every other configuration with S–D mixing in the
  `main` and `floor2` sweeps (26 and 64 more system fits, all matched), and the `joint` and `joint2` fits of
  the 12 models were refit from their seeds (χ² and θ reproduced to 10⁻⁶, widths updated). The released archive of
  the first v1.1.0 commit held the `main` and `floor2` JSON *before* this refresh; it is replaced.
- **analysis**: `rerun_mcmc.py` reruns only the Markov chain of a `stats` run (same seed and steps, no bootstrap
  or LOO) and writes its widths and decay benchmark into the stored run only if the chain is the stored one
  (χ², θ, R̂, n_eff, ppp of χ² and posterior summary, to 10⁻⁶). Run on the 14 `stats` runs with S–D mixing in H:
  the 12 chains of the physical set were reproduced, so their decay posterior predictive p-values are now
  recomputed. The two contrast models, D GI run and D free run, have chains that do not converge (R̂ up to 2.5,
  and ≈ 10¹² in c c̄ for D free); their reruns are different chains, which replace the stored ones
  (`--replace-chain`, marked `"rerun": true`).
- **analysis**: `validity.mixing_angle` uses the same sign (the two roots for ψ(3770) of C const (s free) are
  −0.1° and +37.8°, previously +0.1° and −37.8°).

### Changed

- **analysis**: the decay posterior predictive p-value is reported only where the `stats` run carries the
  same widths as the main run (`tables.widths_agree`, tested in `test_model_selection.py`), so a `stats` run made
  with an older width code is shown as “–” instead of being mixed with refreshed widths.
- **docs**: every figure of the report is regenerated with ROOT 6.40.04 from the refreshed JSON, and
  `tables.md` and `data/*.csv` by `analysis/analyze.py`.
- **analysis**: the mass-and-width study (`widths` sweep) was recomputed for the 12 models with S–D mixing in H
  after the sign fix; the parameters move by at most 1.2σ, and `mass_width_fit.csv` and `tables.md` are updated.
- **docs**: the description of the leptonic amplitude in `analysis/analyze.py` and `tables.md` had the old sign
  (`R_S + 5R″_D/…`); it now reads `R_S − 5R″_D/…`.
- **analysis**: the best compromise is the model whose worst failed check is the mildest, graded in standard
  deviations (`selection.py`, `model_selection.best_compromise`), not the model with the fewest failures. The
  physical set now names B APT (2.2σ) in place of C const (s free) (4.1σ). The count rule stays as
  `best_by_count`. The winner rule is unchanged: no model passes. `selection.csv` has the new columns
  `severity` and `sev`, and `tables.md` the ranking by worst failure.
- **docs**: REPORT §5 (the worked example) and the figures of §5–§7 feature B APT, the best compromise of the
  worst-failure rule; up to v1.0.0 they featured C const (s free).
- **docs**: the |R(0)|² audit of η_c over J/ψ is stated as an NLO statement (it is proportional to K_ee/K_γγ,
  and both factors are large beyond one loop); the earlier wording that the discrepancy exceeds any plausible
  shift of K was an overclaim.

### Added

- **release**: `.zenodo.json` and an updated `CITATION.cff` for the archive at Zenodo; the fit results of the
  paper (`results/main`, `floor2`, `nested`, `widths`, `joint2`, `cv`, `stats`) as `results-archive/results-v1.1.0.tar.gz`
  with its SHA-256, and the instructions to unpack them (`results-archive/README.md`).
- **tests**: `tests/data/pdg-subset.sqlite`, a 725 kB extract of the PDG file for the fitted states (CC BY 4.0),
  and `tests/pdg_path.hpp`; the fit, run and validation tests now run in CI instead of skipping. 6j symmetry
  and triangle tests and a test of the E1 angular factor for every multiplet and its sum rule.
- **analysis**: `validity.origin_ratio_rows`, the |R(0)|² ratio of η_c(1S) to J/ψ(1S) against what the PDG widths
  require (`origin_ratio.csv`): 1.40–2.03 in all 19 models against 0.55 (1.57–3.48 before the sign fix).
- **docs**: the Godfrey–Isgur parameter cross-check (VALIDATION.md).
- **tests**: `GI.ReproducesTableIOfBarnesGodfreySwansonForCharmonium`, 31 levels of Table I of Barnes, Godfrey and
  Swanson (hep-ph/0505002, GI column; the table was read from the paper): all within 3 MeV except the 1S doublet
  (7–8 MeV below; basis converged to 0.01 MeV) and the 4S/1S tolerances noted in the test.

## [1.0.0] - 2026-11-12

First stable release: heavy-quarkonium spectroscopy with the Gaussian Expansion Method, fitted to the PDG
and compared by a full statistical analysis.

### Added

- **gem**: geometric Gaussian bases (real and complex-range), closed-form matrix elements, spin algebra
  with coupled channels, the generalized eigensolver with canonical orthogonalization, level tracking,
  variational basis optimisation and nested-size convergence (n → 2n − 1).
- **models**: A/B (Cornell, screened; constant or running couplings; spin terms none, first-order or
  smeared; optional semi-relativistic kinetic energy) and C/D (Godfrey–Isgur relativized, screened), with
  Feynman–Hellmann parameter derivatives.
- **fit**: Levenberg–Marquardt and Minuit2; the theory floor (Paule–Mandel) solved with the full PDG
  covariance, with its Q-profile interval; held-out refits (leave-one-out, leave-multiplet-out) that
  re-solve the floor, with calibration of the standardised misses; decays in the χ² (widths with
  parametric and theory errors, the held-out decay benchmark, `--fit-widths`); Bayesian inference with
  the floor marginalised and posterior predictive checks (`--mcmc`); joint c c̄ + b b̄ fits with shared
  parameters (`--shared b`) and a likelihood-ratio universality test; the truncation diagnostic of the
  omitted −⟨p⁴⟩/8m³ term; bootstrap, jackknife.
- **data**: PDG SQLite reader: summary-table masses with their common systematics, partial widths or
  summary-table branching fraction × total width.
- **obs**: wave functions (components, weights, norm, radial nodes, expansion coefficients), moments,
  ⟨p⁴⟩, annihilation widths at LO and NLO with the MS-bar α_s and a scale band, S–D mixed leptonic widths.
- **cli**: `qgem`, the end-to-end run over every PDG state with text and JSON output: every number with
  its uncertainty (the B_c from parameter draws), parameter and prediction covariances,
  `--wavefunctions`, `--wf-band`.
- **root**: optional Minuit2 bridge (Migrad, Hesse, Minos), the default minimiser in a ROOT build.
- **analysis**: sweep driver over 80 configurations and the studies; a pre-registered selection rule
  (observables: Pearson χ² of masses at one declared error and of the held-out decays, Holm-corrected;
  physics: nodes, heavy-quark masses, lattice string tension, P-wave spin structure, convergence,
  ⟨v²⟩; the decays in Γ and in ln Γ); information criteria, Wilks tests with Holm and Benjamini–Hochberg, cross-validation, model
  averaging, Kendall τ, limits of the potential description, joint fits, widths, Bayesian posteriors,
  and a validity audit; ROOT figures with uncertainties.
- **docs**: analysis report, method walk-through with the pre-registered rule and references,
  verification map, roadmap, algorithm chart, notes with the v1.0.0 addendum.
- **build**: Eigen 5.0 required.

### Fixed

- The floor equation used the diagonal of the PDG covariance while the χ² used all of it (b b̄ χ² = 8.996
  for ν = 9); it now uses the full covariance.
- Held-out predictions were scored with the full-data floor, so a state set its own error bar; the floor
  is now re-solved without it and the parametric error is included.
- Two Godfrey–Isgur parametrisations that give the same fit were both counted in the physical set.
- Smeared contacts narrower than the basis (σ·r₁ > 1) and collapsing spectra are refused by the χ².
- The registered decay test could not reject an overprediction: its theory error is proportional to the
  prediction, so its pull is bounded below by −1/f (about −2). Found after the final sweeps; the selection
  now also requires the same test on ln Γ (symmetric), so the amendment only adds rejections. With it no
  model passes; the report gives the linear, log and combined verdicts.

[1.0.0]: https://github.com/LeventKaanOguz/Quarkonium-System/releases/tag/v1.0.0
