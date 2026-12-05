# Quarkonium-System

[![build](https://github.com/LeventKaanOguz/Quarkonium-System/actions/workflows/build.yml/badge.svg)](https://github.com/LeventKaanOguz/Quarkonium-System/actions/workflows/build.yml)
[![clang-format](https://github.com/LeventKaanOguz/Quarkonium-System/actions/workflows/clang-format.yml/badge.svg)](https://github.com/LeventKaanOguz/Quarkonium-System/actions/workflows/clang-format.yml)
[![license: MIT](https://img.shields.io/badge/license-MIT-blue.svg)](LICENSE)

Heavy-quarkonium spectroscopy (c c̄, b b̄, B_c) with the **Gaussian Expansion Method**, in C++23 with Eigen and an
optional **CERN ROOT** layer (Minuit2 minimisation, the figures and the ROOT file). Four potential models, five forms of the
running coupling, three treatments of the spin terms and their extensions are fitted to the PDG states below the
open-flavour threshold (all eight of c c̄; the 13 S- and P-wave states of b b̄, while Υ₂(1D) and χ_b1,2(3P) are
predicted). They predict every other PDG state, the leptonic and two-photon widths, and the B_c, and are compared by a
full statistical analysis.

<p align="center"><img src="docs/report/figures/residuals_bbar.png" width="820" alt="model minus PDG for bottomonium"></p>

**Results** ([report](docs/report/REPORT.md); numbers at the declared error of v1.3.0, see below):

- **No model passes the selection rule as amended (see below)**: good masses *and* decays, *and* physically sound.
  Of 19 physical models, 8 fail exactly one check, spread over three different checks:
  - the spin terms in the Hamiltonian overpredict Γ_γγ(χ_c0) 5–17×;
  - screened running-coupling models underpredict Γ_ee(Υ(3S)) by 29–38 %;
  - B const and A frozen pass the decays but miss the lattice string tension.

  Best compromise: B frozen smeared, whose worst failed check, Γ_γγ(χ_c0) in the log form, is 2.0σ; B APT smeared
  (2.1σ) and B APT (2.2σ, the best compromise at the Paule–Mandel error of v1.1–v1.2) are within 0.25σ of it, so the
  ranking is no preference. Models are ranked by their *worst* failure in standard deviations, not by how many checks
  they fail; the v1.0.0 count rule named C const (s free), which fails the c c̄ decays at 4.1σ (Γ_γγ(χ_c0) ×13).
- **A sign bug in the S–D leptonic width was fixed** (the D-wave amplitude is R_S − 5R″_D/(2√2 m²) in the
  Condon–Shortley convention); it changed Γ_ee in the 12 models with S–D mixing in H, and the selection was
  recomputed, with every stored width of the analysed sweeps, the decay posterior predictive p-values and every
  figure (CHANGELOG, REPORT note).
- **η_c and J/ψ at the origin.** |R(0)|² of η_c over J/ψ, from the models' own widths, is 1.40–2.03 in all 19
  models against about 0.55 required by the PDG widths and the same NLO QCD factors (the η_c → γγ NNLO coefficient is large and negative, so this is an NLO statement).
- **Masses at one declared error**, fixed by physics and not by the residuals (v1.3.0): the part of the first omitted
  relativistic term −⟨p⁴⟩/8m³ that the parameters cannot absorb, pooled over the A/B models: c c̄ 15.9 MeV, b b̄
  3.32 MeV. 16 of 19 models pass the mass tests (3 at half and 19 at twice that error). The Paule–Mandel error pooled
  over the residuals (v1.1–v1.2: 13.3 and 3.87 MeV) agrees within 17 %. Without a theory error every model is
  rejected; the decays and the physics checks decide.
- **The decay test was amended after the results were seen.** The linear test cannot reject an overprediction:
  its pull is bounded below by −1/f. Both the linear and the log form are now required, so the amendment only
  adds rejections. With the registered linear test alone, three models pass (C const (s free), B APT smeared,
  B frozen smeared). All three verdicts are reported.
- **Lowest theory floor:** A APT smeared, at 7.3 / 2.3 MeV. It has the best LOO predictive density, but
  √b = 0.34–0.37 GeV, against about 0.44 GeV on the lattice.
- **One string tension for c c̄ and b b̄** is accepted in 12 of 19 models. The joint fit brings the median B_c
  miss from 28 to 10 MeV.
- **Above the open-flavour threshold** every model misses by 30–100 MeV, the size of the coupled-channel shifts
  these models omit.

**Documentation:** [documentation site](https://leventkaanoguz.com/Quarkonium-System/) (tutorials, reference,
derivations, how the code was written; source in `docs/`) · [analysis report](docs/report/REPORT.md) · [plan](PLAN.md) · [roadmap](ROADMAP.md) · method, verification map and lecture notes of v1.x:
[EXPLANATION](https://github.com/LeventKaanOguz/Quarkonium-System/blob/v1.4.0/docs/EXPLANATION.md), [VALIDATION](https://github.com/LeventKaanOguz/Quarkonium-System/blob/v1.4.0/docs/VALIDATION.md), [notes](https://github.com/LeventKaanOguz/Quarkonium-System/blob/v1.4.0/docs/notes/quarkonium_gem_notes.pdf)

## Models

| | kinetic energy | potential | α_s (`--running`) |
|---|---|---|---|
| **A** | p²/2m_r, or √(p²+m²) − m (`--kinetic rel`) | Cornell −4α_s/3r + br, Breit–Fermi spin terms | `const` `gi` `frozen` `apt` |
| **B** | as A | A with screened confinement (b/μ_s)(1 − e^{−μ_s r}) | `const` `gi` `frozen` `apt` |
| **C** | √(p²+m²) | Godfrey–Isgur relativized (smeared, momentum-dependent) | `const` `gi` `free` |
| **D** | √(p²+m²) | C with screened confinement | `const` `gi` `free` |

Options: an additive constant c (`--c on`), the one-loop short-distance potential of A/B with constant coupling (`--one-loop --mu-ref GeV`), the closure-free GI sandwiches (`--gi-sandwich exact`), the spin treatment of A/B (`--spin none|first|smeared`), a fitted
screening mass (`--fit-mu-s`, or `--mu-s fit`; `--shared mu_s` shares it between c c̄ and b b̄), complex-range Gaussians in the basis of A/B (`--complex n,rho1,rhomax,omega`; refits of all 56 variants reproduce the real-basis levels, see CHANGELOG), a log of everything printed (`--log FILE`), and for C/D the smearing slope s in place of σ₀ (`--fix sigma0=0.1 --free s`).
That gives 80 configurations, all fitted and compared.

## Build and test

Requirements: CMake ≥ 4.1, a C++23 compiler (GCC 14+), Eigen ≥ 5.0, GoogleTest, SQLite3.
Optional: CERN ROOT ≥ 6.30 (detected automatically: Minuit2, then the default minimiser, and the figures of the
report), Python 3 (test of the Python binding).

```bash
cmake --preset release && cmake --build --preset release && ctest --preset release
cmake --preset asan    && cmake --build --preset asan    && ctest --preset asan     # sanitizers
```

The PDG data are the PDG's SQLite file `pdg-2026.0.sqlite` (PDG API page, pdg.lbl.gov), placed in `data/`. It is
not redistributed. Without it the tests use `tests/data/pdg-subset.sqlite`, the rows of the states this code fits
(PDG data, CC BY 4.0; see `tests/data/README.md`), so the CI runs the fit tests too. The sweeps and the report need the full file.

## Run

One program, `qs`, with a command for every task (`qs` alone lists them; `docs/API.md`).

```bash
./build/release/qs fit                                   # model A, constant α_s: c c̄ and b b̄ fits, B_c prediction
./build/release/qs fit --model A --running apt --spin smeared --loo --lmo
./build/release/qs fit --model D --running const --fix sigma0=0.1 --free s
./build/release/qs fit --kfold 4 --learning-curve --nested-check 0.1
./build/release/qs fit --model A --running apt --spin smeared --shared b      # joint fit: one string tension
./build/release/qs fit --model A --running apt --spin smeared --fit-widths    # masses and widths together
./build/release/qs fit --bootstrap 400 --mcmc 6000 --threads 8 --out result.json   # Bayesian posterior
./build/release/qs fit --help
```

Per system the output gives:

- the fit: its theory floor σ_th with the Q-profile interval, and the χ² with experimental errors alone;
- the parameters with errors and correlations;
- every PDG state with its model value, parametric and numerical errors, pull and leverage;
- size, velocity and the truncation diagnostic of every state;
- every wave function: partial-wave weights, norm, radial nodes, expansion coefficients (`--wavefunctions`);
- the e⁺e⁻ and γγ widths at LO and NLO with parametric and theory errors, and the decay benchmark;
- with `--loo`/`--lmo`, held-out predictions and their calibration; with `--mcmc`, the Bayesian
  posterior and its posterior predictive checks; with `--shared`, the joint fit and the B_c.

`--out` writes the same as JSON.

## Use from other languages

Every language drives the same engine through one request object (`docs/API.md`): `libqs` with a C interface
(`src/capi/qs.h`) and bindings for C++, Python, Julia and the Wolfram Language (`bindings/`).

```bash
echo '{"task":"spectrum","model":{"family":"AL1"},"particles":["c","c~"]}' | ./build/release/qs run -
PYTHONPATH=bindings/python python3 -c 'import qs; print(qs.meson_mass({"family":"AL1"},"c","c",S=1))'
```

Besides the fitted models A–D, the potentials AL1, AL2, AP1 and AP2 of Semay and Silvestre-Brac are available for
two to five bodies.

## Analysis

```bash
./build/release/qs sweep all       # every sweep, in dependency order (hours; resumable)
./build/release/qs sweep stop      # stop running sweeps and their fits
./build/release/qs selection results --csv selection.csv   # the model-selection rule
./build/release/qs report results  # tables, CSVs and (with ROOT) figures and ROOT file -> docs/report/
```

The report lists every state of every model with J^PC, datum, model value, both errors (the declared truncation error
σ_th and the Paule–Mandel error σ_PM), the pull at each and the convergence flag of the fit
(`docs/report/states.md` for the selected model, `data/states.csv` for all). Figures need a build with CERN ROOT. The
analysis is C++; the Python scripts of v1.x are in the v1.x tags.

A model wins only by a pre-registered rule: it must reproduce the observables (Pearson χ² of the masses at
one declared error, and of the measured widths in Γ and in ln Γ as a held-out benchmark, Holm-corrected) and be physically
sound (non-degenerate, converged, correct radial nodes, heavy-quark masses, lattice string tension, P-wave
spin structure, ⟨v²⟩ < 0.5); among those, the lowest AIC. Also reported:

- Bayesian posteriors with the theory floor marginalised, and posterior predictive checks;
- information criteria (AIC, AICc, BIC, Laplace evidence) at the declared error and at 10 MeV;
- likelihood-ratio tests with Holm and Benjamini–Hochberg corrections;
- cross-validation (leave-one-out, leave-multiplet-out, repeated K-fold, learning curves);
- predictions of the states above threshold;
- residual-structure tests;
- model averaging (Akaike, pseudo-BMA, stacking);
- the rank agreement of all these criteria (Kendall τ).

Parameter errors are compared five ways: linear, Minos, bootstrap, MCMC and jackknife.

## Method

```mermaid
flowchart TD
  A[PDG SQLite + config/*.states] --> D[Dataset: masses, PDG covariance]
  C[qs fit: model, α_s, spin, options] --> M[Model A/B/C/D, parameters θ]
  M --> G["GEM: geometric Gaussian basis<br/>(r₁, r_max variational; n nested-converged)"]
  G --> E["H c = E S c per channel<br/>(canonical orthogonalization)"]
  E --> L[levels, masses, Feynman–Hellmann ∂M/∂θ]
  D --> X["χ² with V = V_PDG + σ_th² W, theory floor σ_th"]
  L --> X
  X --> F{"minimiser: Levenberg–Marquardt or Minuit2,<br/>seeded multistart"}
  F -->|"σ_th not converged"| X
  F --> U["errors: linear, Minos, bootstrap, Bayesian, jackknife;<br/>LOO, LMO, K-fold; σ_num"]
  U --> P["every PDG state, wave functions,<br/>widths (decay benchmark), B_c<br/>text + JSON"]
  P --> R["qs: sweeps → ROOT TTrees,<br/>goodness of fit, figures, report"]
  R --> W["pre-registered selection:<br/>observables + physics →<br/>winner or best compromise"]
```

Detailed chart and walk-through of v1.x: [algorithm.svg](https://github.com/LeventKaanOguz/Quarkonium-System/blob/v1.4.0/docs/figures/algorithm.svg), [EXPLANATION.md](https://github.com/LeventKaanOguz/Quarkonium-System/blob/v1.4.0/docs/EXPLANATION.md).

## Example: the stored wave functions in a hot medium

`python3 examples/medium_dissociation.py results/main/A-const-coff-first.json --out results/medium` rebuilds the radial
function of every S and P state from the coefficients in the JSON and puts it into the Debye-screened potential
V_T = −C_F α_s e^{−μr}/r + (b/μ)(1 − e^{−μr}). It prints (and writes as JSON, text and a figure) the screening mass μ*
at which the state is no longer bound, at first order in the vacuum wave function (a lower bound of μ*, no
diagonalization) and from a new Gaussian diagonalization. It needs numpy, scipy and matplotlib and runs in about two
minutes; `python3 examples/test_medium_dissociation.py` checks it against the Coulomb levels and the Yukawa critical
screening. The spin terms of the fit are not carried into the medium, and the conversion of μ to a temperature (`--g`,
`--nf`) is indicative only. Section XI of the paper describes the result.

## Baryons and tetraquarks (v1.4)

`qs few` solves three- and four-quark systems with the same method: correlated Gaussians in Jacobi coordinates
(Hiyama rearrangement channels plus a fully correlated set), colour and spin built from explicit tensors, the Pauli
principle, and complex scaling for resonances. Models A and B are extended with the colour factor −3/16 λᵢ·λⱼ on every
pair and **the parameters of the meson fits, with no new parameter**; systems with light quarks use the AL1 potential,
a published global fit, because the quarkonium fits fix no light-quark parameter.

```bash
# Omega_ccc in Model A (APT coupling, smeared spin terms), parameters of the c c-bar fit
build/release/qs few --model A --running apt --spin smeared \
    --theta c:1.66806,1.96572,0.116956,0,1.53957,0.1 --particles c,c,c --S 1.5
# T_bb in AL1 (isospin 0), ranges scaled with the reduced mass
build/release/qs few --potential al1 --particles b,b,u,d --anti 0,0,1,1 --S 1 --isospin0 2,3 \
    --basis 6,0.05,6 --rmax-cluster 12 --random 200 --mass-scale 1
# the same state from a small grid plus 250 Gaussians chosen by stochastic variational selection: deeper, faster
build/release/qs few --potential al1 --particles b,b,u,d --anti 0,0,1,1 --S 1 --isospin0 2,3 \
    --basis 3,0.1,4 --rmax-cluster 6 --random 50 --mass-scale 1 --select 250
build/release/qs multiquark --jobs 2  # every A/B model of the physical set -> docs/report/multiquark.md
build/release/qs al1                  # light-quark systems in AL1 -> docs/report/al1.md
```

Both write the tables of the notes (`docs/report/tex/`) from their CSVs.

Five bodies: the pentaquark q q q q q̄ in L = 0 (`--particles c,c,c,c,c --S 1.5 --basis 3,0.1,6 --random 30`),
with its three colour singlets, five, four or one spin state (S = 1/2, 3/2, 5/2), the Pauli principle among the quarks,
and rearrangement channels of baryon + meson and quark-pair + quark-pair + antiquark form. The matrices are dense
(spatial functions × up to 15 spin-colour states), so the basis per coordinate stays small (n = 3 gives 567 channel
functions and takes minutes); the engine is validated for N = 5 against exact answers, and no convergence study or
pentaquark spectrum is claimed. For four identical quarks antisymmetry fixes every colour weight at 1/3.

What comes out: the triply heavy baryons Ω_ccc, Ω_bbb, Ω_ccb, Ω_bbc of the 15 models agree with lattice QCD to about
one lattice error (≈ 20 MeV) or better; no cc c̄c̄ or bb b̄b̄ tetraquark is bound (the lowest levels are two-meson
continuum states, shown by a stabilisation test); in AL1 the engine reproduces the published mesons and the deeply
bound T_bb. Reports: [multiquark](docs/report/multiquark.md), [AL1](docs/report/al1.md).

Derivations of v1.4: [multiquark_gem_notes.pdf](https://github.com/LeventKaanOguz/Quarkonium-System/blob/v1.4.0/docs/notes/multiquark_gem_notes.pdf); the v2 notes are in preparation. The engine is tested against
exact answers (harmonic forces, the positronium ion and molecule, the meson solver for N = 2, the published AL1 mesons).
Not yet: Models C/D for N > 2, orbital excitations, Y- or flip-flop-shaped confinement (ROADMAP M42, M43).

## Layout

| path | contents |
|---|---|
| `src/core`, `src/math`, `src/linalg` | types, special functions, quadrature, generalized eigensolver |
| `src/basis`, `src/me` | Gaussian bases (real and complex-range); closed-form matrix elements |
| `src/spin` | ⟨S₁·S₂⟩, ⟨L·S⟩, ⟨S₁₂⟩, channels |
| `src/models` | parameters, matrix cache, models A/B (`nr_model`), C/D (`gi_model`), running couplings |
| `src/solve`, `src/obs`, `src/hyper` | levels and tracking; observables; basis optimisation and convergence |
| `src/data`, `src/fit`, `src/stats` | PDG reader; χ², minimisers, theory floor, cross-validation; bootstrap, MCMC |
| `src/few` | N-body (N = 2–5) Gaussian expansion: Jacobi coordinates, correlated Gaussians, colour and spin, Pauli, complex scaling; Models A/B and AL1 for N quarks |
| `src/analysis` | sweeps, statistics, model selection, tables of the report, multiquark runs |
| `src/root` | optional ROOT bridge: Minuit2 Migrad/Hesse/Minos; figures of the report and the ROOT file |
| `src/report`, `src/apps` | the end-to-end run; the command line `qs` |
| `config/` | which PDG state is which model level |
| `tests/` | GoogleTest (`root/`: ROOT build; `validation/`: slow statistics suite) |
| `examples/` | an application of the stored wave functions: quarkonium in a Debye-screened medium (`medium_dissociation.py`, test `test_medium_dissociation.py`) |
| `docs/report/` | the analysis report: tables, figures, CSVs and the LaTeX tables the papers input |

Units: GeV and GeV⁻¹, ħ = c = 1.

## Long runs on another machine

On a machine without admin rights (e.g. a group server with Ubuntu 22.04) or with a recent system toolchain:

```bash
git clone https://github.com/LeventKaanOguz/Quarkonium-System && cd Quarkonium-System
scripts/bootstrap.sh                 # toolchain in ~/.qs if needed (micromamba, conda-forge), build, fast tests
cp /path/to/pdg-2026.0.sqlite data/  # the PDG file (not redistributed)
scripts/run.sh sweep main            # background job on all cores, log in logs/; rerun the same command to resume
```

## Citation and license

Altuğ Özpineci and Levent Kaan Oğuz. See [CITATION.cff](CITATION.cff). Released under the [MIT license](LICENSE).
