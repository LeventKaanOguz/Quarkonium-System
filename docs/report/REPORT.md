# Heavy-quarkonium spectroscopy across 80 model configurations

> This report was written for v1.4. Its tables, CSV files and figures were regenerated with v2.2.0 from a full rerun of
> every sweep (`qs sweep all`, then `qs report`); the commentary is as written, apart from §7.6, §8 and §9. The
> selection, the a-priori verdicts, the goodness-of-fit tables and the level tables agree with the v1.4 ones to 1 %
> or better. What differs: the Minos errors of B APT (blank for b b̄, where the one-start Minuit2 run ends in another
> minimum), minimiser diagnostics, and some quantities of fits with an unconstrained direction (mainly C free and
> D free). The [development log](../P0c.md) has the comparison record by record. The scripts under `analysis/` named
> below are in the v1.x tags.

*qgem v1.3.0 analysis report. The declared mass error is new in v1.3.0 (next note); the rest is the v1.1.0 analysis (S–D sign fix; see the second note). Every number comes from `analysis/sweep.py` and `analysis/analyze.py` (PyROOT,
ROOT 6.40.04). Each table has a CSV in [`data/`](https://github.com/LeventKaanOguz/Quarkonium-System/tree/main/docs/report/data), each figure a PDF in [`figures/`](https://github.com/LeventKaanOguz/Quarkonium-System/tree/main/docs/report/figures), and all
generated tables are in [`tables.md`](tables.md). Data: PDG 2026 (`pdg-2026.0.sqlite`). Methods:
[`EXPLANATION.md` (v1.4.0)](https://github.com/LeventKaanOguz/Quarkonium-System/blob/v1.4.0/docs/EXPLANATION.md).*

**Note on v1.3.0: the declared mass error is now fixed by physics, not by the residuals.** Up to v1.2.0 the
declared mass error was the Paule–Mandel estimate pooled over the physical set: the σ at which the PDG residuals of
the 19 models give Σχ² = Σν. The ensemble χ²/ν was therefore 1 by construction, and the mass grade measured each
model against the ensemble, not against the data. From v1.3.0 the declared error is the size of the first omitted
relativistic term, −⟨p⁴⟩(1/8m₁³ + 1/8m₂³), that the models cannot absorb by refitting (the truncation test,
`absorb_shift`), pooled over the 15 A/B models of the physical set (`sweep.apriori_floors`). It is built from the
models' wave functions; no PDG residual enters it (`analysis/test_apriori.py` checks this). Every model is refitted
at it and at half and twice it (sweeps `apriori`, `apriori_half`, `apriori_double`; `analysis/apriori.py`,
[`apriori.md`](apriori.md)):

| | c c̄ | b b̄ |
|---|---|---|
| a-priori declared error (68 % interval) | **15.91 MeV** (14.64–17.58) | **3.32 MeV** (3.09–3.60) |
| Paule–Mandel, pooled residuals (v1.2 rule) | 13.30 MeV | 3.87 MeV |
| ensemble Σχ²/Σν at the a-priori error | 0.70 (p = 0.98) | 1.30 (p = 0.005) |
| models passing the mass tests at ½× / 1× / 2× | | 3 / 16 / 19 of 19 |
| models passing everything at ½× / 1× / 2× | | 0 / 0 / 3 of 19 |

What this shows:

- **The data-estimated error was physical.** The physics estimate and the residual estimate agree within 17 % in both
  systems (ratios 0.84 and 1.17). In b b̄ the models miss by 14 % more than the p⁴ term alone predicts (√1.30): the Darwin, orbit–orbit and
  1/m terms are of the same order and are not in the estimate. In c c̄ the p⁴ term slightly overestimates the misfit.
- **No model passes at the declared error,** as before. The best compromise is B frozen smeared (worst failure
  1.96σ: Γ_γγ(χ_c0), log form, c c̄), with B APT smeared (2.08σ) and B APT (2.19σ, Υ(3S) width) within 0.25σ of it:
  the ranking among the screened models is not stable under the choice of the declared error, and should not be read
  as a preference.
- **The mass verdict depends strongly on the declared error:** 3, 16 and 19 of 19 models pass the mass tests at
  ½×, 1× and 2×. At 2× three models pass everything (A const smeared, B APT smeared, B frozen smeared), because the
  parametric errors that enter the decay test grow with the declared error too. A truncation estimate is uncertain by
  a factor of order one, so the mass test alone cannot rank these models; the decays and the physics checks do.

The rest of this report (Summary through §7) is the v1.1.0 analysis at the Paule–Mandel error and still features
B APT; its conclusions about the decays, the string tension and the states above threshold do not depend on the
declared mass error.

**Note on the v1.1.0 revision.** The leptonic width of an S–D mixed ³S₁ state had the D-wave amplitude with the wrong
sign (`width_ee_SD`, now fixed; derived and tested in `analysis/test_sd_sign.py`, CHANGELOG). It touches Γ_ee of
J/ψ, ψ(2S), ψ(3770), … and Υ(nS) in the 12 physical-set models whose Hamiltonian contains S–D mixing (smeared
A/B, all of C/D); first-order A/B and masses are not affected. The stored `widths` and `decay_benchmark` blocks of
every configuration with S–D mixing were recomputed from a fixed-floor, fixed-start refit that reproduces the
stored χ² and θ (`analysis/refresh_widths.py`; every refit matched, none was left out): all 44 such configurations
of the `main` sweep (26 system fits in the last pass), all of the `floor2` sweep (64 in the last pass), and the
`joint` and `joint2` fits (refit from their seeds; χ² and θ reproduced to 10⁻⁶). The mass-and-width fit study
(`widths` sweep) was refit. The Markov chains of the 14 affected `stats` runs were run again with the same
seeds (`analysis/rerun_mcmc.py`); the 12 chains of the physical set came out the same as the stored ones (to 10⁻⁶),
so only the widths and the decay posterior predictive p-values in them changed. The chains of the two contrast
models (D GI run, D free run) do not converge and are not reproducible; their rerun chains replace the stored ones. Gate 1, the selection, the best compromise, every width
number, every p-value and every figure below are recomputed (`python3 analysis/analyze.py`, PyROOT 6.40.04).

## Summary

**No model passes the selection rule as amended (§2.3).** The rule, fixed before the final sweeps, has two
gates:

- **Gate 1, observables.** No rejection of the masses or of the measured decays.
- **Gate 2, physics.** Seven checks on the physical soundness of the fit.

Of the 19 models in the physical set, 9 fail exactly one check, spread over four different checks:

| model | the one failed check | what it gets wrong |
|---|---|---|
| C const (s free), GI relativized | decays c c̄ (log form) | Γ_γγ(χ_c0) is 13 × the PDG value |
| A const smeared | decays c c̄ (log form) | Γ_γγ(χ_c0) is 8 × the PDG value |
| B frozen smeared | decays c c̄ (log form) | Γ_γγ(χ_c0) is 7 × the PDG value |
| B APT smeared | decays c c̄ (log form) | Γ_γγ(χ_c0) is 6 × the PDG value |
| B APT, screened, first-order spin | decays b b̄ (linear form) | Γ_ee(Υ(3S)) is 33 % low |
| B frozen | decays b b̄ (linear form) | Γ_ee(Υ(3S)) is 37 % low |
| B const | string tension | √b (b b̄) = 0.512 ± 0.003 GeV; lattice gives about 0.44 |
| A frozen | string tension | √b (b b̄) = 0.383 ± 0.003 GeV |
| A const | heavy-quark masses | m_b − m_c = 3.284 ± 0.022 GeV, below the window [3.342, 3.457] |

The **best compromise** (v1.1.0) is the model whose *worst* failed check is the mildest: B APT, whose only
failure is the linear decay test of b b̄ at Holm p = 0.03 (2.2σ; AIC 48.2). The v1.0.0 rule counted failures
(fewest, then the lowest AIC) and named C const (s free): one failure, but a log-form decay test at 4.1σ
(Γ_γγ(χ_c0) ×13). B const, whose AIC is 0.6 higher, fails √b by 11σ in parametric errors. A count treats
these three cases alike; the worst-failure rule does not. Sections 5–7 and the figures feature B APT.

1. **What the result means for the physics.** No configuration in the ensemble describes the masses, the
   annihilation widths and the physics constraints together.
   - Models with the spin terms in the Hamiltonian (smeared A/B, all of C/D) overpredict the χ_c0 two-photon
     width by a factor of 5–17. Their ³P₀ wave function is pulled in too far at short distance (§4.2).
   - The screened models with running couplings describe the P waves but underpredict the Υ(3S) leptonic width:
     by 33–38 % with first-order spin terms (B APT, frozen, GI run), by 29–33 % with smeared ones. The
     unscreened running-coupling A models are 21–29 % low. Their |R_3S(0)|² is too small.
   - The first-order models A const, B const and A frozen pass the decays but fail the string tension or the
     quark masses.
2. **Masses alone do not discriminate.** At one declared mass error for all models, 17 of 19 models pass the
   mass test. The declared error is c c̄ 13.3 MeV and b b̄ 3.9 MeV, from the Paule–Mandel estimator pooled
   over the ensemble. The decays and the physics checks decide.
3. **The decay test was amended after the results were seen (§2.3).**
   - The registered test was linear in Γ, with a theory error proportional to the prediction. A pull in that
     test cannot fall below −1/f, about −2, so the test cannot reject any overprediction.
   - Under it, four models pass both gates (C const (s free), B APT smeared, B frozen smeared, A const smeared)
     and C const (s free) wins on AIC, despite its ×13 Γ_γγ(χ_c0).
   - Gate 1 now also requires the same test on ln Γ, which is symmetric in over- and underprediction. A model
     must pass both forms, so the amendment can only add rejections.
   - All three verdicts are reported: linear, log, and both.
4. **The lowest theory floor is not the best model.**
   - A APT smeared has σ_th = 7.3 MeV (c c̄) and 2.3 MeV (b b̄).
   - It also has the best leave-one-out predictive density (pseudo-BMA weight 0.83).
   - It fails three checks: √b in both systems (0.342 ± 0.013 and 0.372 ± 0.003 GeV) and the χ_c0 width.
     The running-coupling Cornell models fit the spectrum by weakening confinement.
5. **One string tension for c c̄ and b b̄** is accepted in 12 of 19 models by a likelihood-ratio test. The joint
   fit improves the B_c prediction: the median |B_c − PDG| falls from 28 MeV (separate fits) to 10 MeV (joint
   fit).
6. **Above the open-flavour threshold** every model misses by 30–100 MeV. The model-averaged misses include
   ψ(4160) −80 MeV and Υ(10860) −50 MeV. This is the size of the coupled-channel shifts these models leave
   out.
7. **The Bayesian analysis agrees with the frequentist floor.** With σ_th marginalised, the credible intervals
   match the Q-profile intervals in every model. Posterior predictive checks reject nothing in the masses.

## 1. Setup

### 1.1 Data

| system | fitted (below threshold) | predicted (out of sample) | widths in the decay benchmark |
|---|---|---|---|
| c c̄ | η_c(1S), J/ψ, χ_c0,1,2(1P), h_c(1P), η_c(2S), ψ(2S): **8** | ψ(3770), χ_c2(3930), ψ(4040), ψ(4160), ψ(4415): **5** | Γ_γγ: η_c(1S), χ_c0, χ_c2, η_c(2S); Γ_ee: J/ψ, ψ(2S): **6** |
| b b̄ | η_b(1S,2S), Υ(1S,2S,3S), χ_bJ(1P,2P), h_b(1P,2P): **13** | Υ₂(1D), χ_b1,2(3P), Υ(4S), Υ(10860), Υ(11020): **6** | Γ_ee: Υ(1S,2S,3S): **3** |
| B_c | – | B_c⁺: **1**, from parameters interpolated between the two fits or from the joint fit | – |

- The χ_bJ(1P) and χ_bJ(2P) triplets share a common systematic, so their covariance is correlated.
- The widths are PDG partial widths. Where none is given, the width is the summary-table branching fraction ×
  total width: χ_c0, χ_c2 and η_c(2S) → γγ.

### 1.2 Configurations

The sweep covers 80 configurations; [`EXPLANATION.md` (v1.4.0)](https://github.com/LeventKaanOguz/Quarkonium-System/blob/v1.4.0/docs/EXPLANATION.md) describes the models.

- **A** (Cornell) and **B** (screened Cornell), crossed with:
  - four couplings: const, GI running, frozen, APT;
  - c = 0 or c free;
  - spin terms: none, first-order, or smeared;
  - the semi-relativistic kinetic energy;
  - for B, μ_s fitted.
- **C** (Godfrey–Isgur relativized) and **D** (screened GI), crossed with:
  - couplings: const, GI running, or free GI amplitudes;
  - c = 0 or c free;
  - the smearing parameter s fitted;
  - for D, μ_s fitted.

**Physical set: 19 configurations.** These have c = 0 (c is degenerate with the quark mass), spin terms
included, a non-degenerate Fisher matrix (condition < 10¹⁰), and are distinct (two parametrisations that give
the same fit count once). The selection, the grades and the pooled mass error all use the physical set.

**Basis.** n = 37 Gaussians, r₁ = 0.05, r_max = 15 GeV⁻¹. The numerical error σ_num comes from the nested
sizes n → 2n − 1. At n = 37 every level is within 0.1 MeV in 159 of 160 system fits. The exception, A APT +c
b b̄, is off by 3.4 MeV and lies outside the physical set.

## 2. How the models are graded

### 2.1 Standard methods

All grades use standard, published tests; references are in [`EXPLANATION.md` (v1.4.0)](https://github.com/LeventKaanOguz/Quarkonium-System/blob/v1.4.0/docs/EXPLANATION.md) §7b.

| quantity | method |
|---|---|
| declared theory error of the masses | **v1.3.0:** the truncation estimate (unabsorbed −⟨p⁴⟩/8m³ term) pooled over the A/B models of the physical set: c c̄ **15.91 MeV**, b b̄ **3.32 MeV**, with ½× and 2× as a sensitivity band (note at the top). **v1.0–v1.2 (this section):** Paule–Mandel random-effects estimator (Paule and Mandel 1982), solved with the full PDG covariance and pooled over the physical set: c c̄ 13.30 MeV, b b̄ 3.87 MeV. Either way every model is refitted at one error, which favours none of them. |
| interval of a model's own floor | Q-profile (Viechtbauer 2007): the χ² test inverted |
| goodness of fit, masses | Pearson χ²/ν and p = P(χ²_ν ≥ χ²) at the declared error |
| goodness of fit, decays | Pearson χ² of the measured widths against the mass-only fit, which never saw them: linear in Γ, and in ln Γ (§2.3) |
| theory error of a width | α_s truncation (half the scale band μ = M/4 … M, correlated within a one-loop-factor class) in quadrature with the O(v²) NRQCD correction ⟨v²⟩Γ_NLO |
| multiple tests | Holm (1979), within a model |
| Bayesian check | posterior predictive p-values (Gelman, Meng and Stern 1996) |
| residual structure | Wald–Wolfowitz runs test, Shapiro–Wilk |
| comparison | AIC, AICc, BIC, Laplace evidence, Wilks tests (Holm, Benjamini–Hochberg), LOO predictive density, pseudo-BMA, stacking |

The floor σ_th is defined by χ² = ν. It is reported for each model but is **not** a grade: a floor fitted to a
model passes that model by construction.

### 2.2 The selection rule (pre-registered)

The rule and its thresholds were fixed before the 80-configuration sweeps. They are in `analysis/selection.py`
and in [`EXPLANATION.md` (v1.4.0)](https://github.com/LeventKaanOguz/Quarkonium-System/blob/v1.4.0/docs/EXPLANATION.md). The gate 2 thresholds were set while prototyping on one model
(A APT smeared), before the sweeps reported here.

**Gate 1, observables.** No rejection at α = 0.05, after Holm's correction, of four Pearson χ² tests:

- the masses of c c̄ and of b b̄, at the declared error;
- the decays of c c̄ and of b b̄.

All four tests use the same declared-error fit (the `floor2` sweep).

**Gate 2, physics.** Every check below must pass at its threshold. Checks (d)–(f) are applied within 2σ of the
parametric error from the model's own fit (the `main` sweep).

| | check | threshold |
|---|---|---|
| (a) | non-degenerate fit | Fisher condition < 10¹⁰ |
| (b) | basis converged | nested size meeting 0.1 MeV ≤ 37 |
| (c) | radial nodes | nodes = n for every state |
| (d) | heavy-quark masses | m_b − m_c within [3.342, 3.457] GeV, from the spin-averaged B and D mesons |
| (e) | string tension | √b within 0.44 ± 0.04 GeV (lattice), both systems |
| (f) | P-wave spin structure | 1P centre of gravity − h within 2σ of the PDG value; σ combines the declared and the parametric error |
| (g) | non-relativistic expansion | ⟨v²⟩ < 0.5 for every fitted state |

**Ranking.** Among the models that pass both gates, the lowest AIC = χ²_masses + χ²_decays + 2p wins, where p
counts the free parameters of both systems. If no model passes, there is no winner. The model whose worst
failed check is the mildest is then reported as the best compromise (v1.1.0; ties: fewer failed checks, then
AIC). A failure is graded in standard deviations of exceedance: a goodness-of-fit test by z = Φ⁻¹(1 − p/2) of
its Holm-adjusted p; √b and m_b − m_c by the distance beyond the window edge in parametric σ; cog − h by
|difference| over half its 2σ tolerance; ⟨v²⟩ by 2⟨v²⟩/0.5; a degenerate fit, an unconverged basis or wrong
nodes by ∞. This grading was added after the results were seen and does not touch the winner rule: no model
passes either way. The v1.0.0 count rule is kept as a sensitivity (`best_by_count`).

The two gates measure different things:

- **The mass grade is relative to the ensemble.** The declared error is what the physical set as a whole
  achieves.
- **The decay grade is absolute.** It uses the experimental errors plus a standard theory error, from a fit
  that never saw the widths.

### 2.3 Amendment of the decay test (after the results were seen)

**The defect.** The registered decay test is linear in Γ. Its theory error is proportional to the prediction
itself: σ_th = f·Γ_NLO, where f combines the scale band and ⟨v²⟩. The pull is then

  z = (Γ_PDG − Γ_NLO)/(f Γ_NLO) → −1/f  as Γ_NLO → ∞.

With f ≈ 0.5 for charmonium, no overprediction, however large, gives a pull below −2. The test cannot reject an
overprediction. The defect was found after the final sweeps, when the best model under the registered rule,
C const (s free), passed the c c̄ decays with Γ_γγ(χ_c0) = 31.6 keV against 2.43 keV in the PDG.

**The amendment.** Gate 1 now requires **both** forms of the decay test:

- the registered linear test;
- the same Pearson test on r = ln(Γ_PDG/Γ_NLO), with V = D⁻¹(V_th + V_par)D⁻¹ + diag(σ_exp/Γ_PDG)² and
  D = diag(Γ_NLO).

Each form is Holm-corrected over its own four tests. The log form treats the theory error as multiplicative,
so it is symmetric in over- and underprediction. On its own it is milder than the linear form on
underpredictions, since ln(1 + x) < x. That is why the amendment requires both forms rather than replacing one
with the other: it can only add rejections, never pass a model the registered rule rejected. AIC and the
tiebreak keep the registered linear decay χ².

**What changes.** The registered rule passes four models, all of which the log form rejects on the c c̄
two-photon widths. The log form alone would pass two others, which the linear form rejects on the b b̄ leptonic
widths:

| verdict under | passing models |
|---|---|
| linear (as registered) | C const (s free), B APT smeared, B frozen smeared, A const smeared |
| log form alone | B APT, B frozen |
| both (amended rule) | none |

The C++ `decay_benchmark` output and the decay posterior predictive p-value are still in the linear form in
v1.0.0. The log form is computed in `analysis/selection.py` from the logged widths, scale bands, ⟨v²⟩ and
parametric errors. The parametric errors are diagonal as logged.

## 3. Selection result

![selection](figures/selection.png)

*The six goodness-of-fit p-values of every model in the physical set. Filled: passes gate 2. Open: fails it.
Dashed: α = 0.05 before Holm.*

| configuration | p masses c c̄ | p masses b b̄ | p decays c c̄ (lin / log) | p decays b b̄ (lin / log) | AIC | failed checks |
|---|---|---|---|---|---|---|
| C const (s free) | 0.662 | 0.595 | 0.316 / **8.6e-6** | 0.857 / 0.880 | 33.6 | decays c c̄ [log] |
| B const | 0.385 | 0.722 | 0.364 / 0.065 | 0.731 / 0.786 | 34.2 | **√b b b̄ = 0.512 ± 0.003 GeV** |
| B APT smeared | 0.821 | 0.717 | 0.294 / **3.1e-3** | 0.039 / 0.115 | 39.4 | decays c c̄ [log] |
| A frozen | 0.219 | 0.812 | 0.445 / 0.168 | 0.067 / 0.156 | 39.9 | **√b b b̄ = 0.383 ± 0.003 GeV** |
| A const | 0.813 | 0.053 | 0.341 / 0.059 | 0.971 / 0.972 | 41.3 | **m_b − m_c = 3.284 ± 0.022 GeV outside [3.342, 3.457]** |
| B frozen smeared | 0.751 | 0.527 | 0.385 / **4.2e-3** | 0.013 / 0.061 | 43.1 | decays c c̄ [log] |
| A const smeared | 0.294 | 0.021 | 0.300 / **1.7e-4** | 0.973 / 0.972 | 47.9 | decays c c̄ [log] |
| B APT | 0.140 | 0.598 | 0.436 / 0.160 | **7.4e-3** / 0.046 | 48.2 | decays b b̄ [linear] |
| B frozen | 0.085 | 0.433 | 0.404 / 0.159 | **1.3e-3** / 0.018 | 55.1 | decays b b̄ [linear] |
| D GI run (s free) | 0.172 | 0.856 | 0.325 / **8.7e-7** | 0.471 / 0.345 | 34.7 | c c̄ ⟨v²⟩ = 0.51; decays c c̄ [log] |
| B const smeared | 0.086 | 0.494 | 0.519 / **1.6e-3** | 0.821 / 0.850 | 38.7 | **√b b b̄ = 0.512 ± 0.003 GeV**; decays c c̄ [log] |
| A GI run | 0.324 | 0.721 | 0.461 / 0.187 | 0.034 / 0.105 | 41.2 | **√b c c̄ = 0.344 ± 0.025 GeV**; **√b b b̄ = 0.365 ± 0.004 GeV** |
| B GI run smeared | 0.851 | 0.314 | 0.329 / **4.5e-3** | **5.5e-3** / 0.038 | 47.4 | decays b b̄ [linear]; decays c c̄ [log] |
| B GI run | 0.182 | 0.317 | 0.424 / 0.180 | **5.4e-4** / **0.012** | 56.2 | decays b b̄ [linear]; decays b b̄ [log] |
| D const (s free) | 0.546 | 0.972 | 0.334 / **1.6e-5** | 0.837 / 0.858 | 29.6 | c c̄ ⟨v²⟩ = 0.50; **√b b b̄ = 0.507 ± 0.004 GeV**; decays c c̄ [log] |
| A APT smeared | 0.877 | 0.941 | 0.148 / **5.7e-4** | 0.268 / 0.380 | 34.1 | **√b c c̄ = 0.342 ± 0.013 GeV**; **√b b b̄ = 0.372 ± 0.003 GeV**; decays c c̄ [log] |
| A frozen smeared | 0.872 | 0.896 | 0.222 / **7.7e-4** | 0.144 / 0.253 | 35.1 | **√b c c̄ = 0.353 ± 0.011 GeV**; **√b b b̄ = 0.382 ± 0.003 GeV**; decays c c̄ [log] |
| A GI run smeared | 0.877 | 0.734 | 0.184 / **9.7e-4** | 0.080 / 0.175 | 38.8 | **√b c c̄ = 0.336 ± 0.013 GeV**; **√b b b̄ = 0.363 ± 0.004 GeV**; decays c c̄ [log] |
| C GI run (s free) | 0.329 | **1.2e-3** | 0.308 / **2.1e-7** | 0.111 / **0.017** | 60.1 | masses b b̄; c c̄ ⟨v²⟩ = 0.51; decays c c̄ [log]; decays b b̄ [log] |

(Raw p-values. Rejections are after Holm within each form; √b and m_b − m_c are in GeV. The full table, with
every check value and its tolerance, is [`data/selection.csv`](data/selection.csv).)

### 3.1 Robustness

- **Gate 2 at the central values only**, without the 2σ allowance, is passed by 4 of 19 models: B frozen,
  B GI run, B frozen smeared and B GI run smeared. All four fail a decay test of gate 1.
- **Gate 2(f) has little power.** At the declared error, the c c̄ tolerance on cog − h is about ±33 MeV. The
  models give 0.2–16 MeV, against a PDG value of 0.00 MeV, and all pass. At the PDG precision, 17 of 19 would
  fail (§6).
- **Some passes rely on the 2σ allowance.**
  - C const (s free): √b (c c̄) = 0.396 ± 0.020 GeV, m_b − m_c = 3.270 ± 0.051 GeV, and ⟨v²⟩ max = 0.495.
  - B APT: m_b − m_c = 3.332 ± 0.094 GeV.
  - Both central values of m_b − m_c are below the window.
- **Raw p below 0.05, passed after Holm.**
  - A const smeared: masses b b̄, p = 0.021.
  - B APT: decays b b̄ in the log form, p = 0.046.

## 4. Goodness of fit

### 4.1 Masses at the declared error

| | |
|---|---|
| ![ranking](figures/ranking_floor.png) | ![intervals](figures/floor_intervals.png) |

*Left: each model's own floor. Right: its Q-profile interval, 68 % (thick) and 95 % (thin).*

**The mass test.** 17 of 19 models pass the combined mass test at 5 %. The two failures:

- A const smeared, p = 0.027;
- C GI run (s free), p = 0.0025, failing in b b̄ (χ²/ν = 2.91).

With ν = 4 in c c̄, the c c̄ test has little power.

**Without a theory error, every model is rejected.** Cochran's Q, using only the PDG errors, is 7 × 10⁴ to
3 × 10⁶ for c c̄ and 4 × 10² to 2 × 10⁴ for b b̄. No potential model reaches the precision of the data. The
declared error is therefore a required part of the model, estimated once for the ensemble.

**Out-of-sample calibration.** Each fitted state is predicted by a refit without it, with the floor re-solved.
The standardised misses have the expected t-distribution width:

| system | left out | RMS t | expected |
|---|---|---|---|
| c c̄ | single states (LOO) | 1.95 | 1.70 |
| b b̄ | single states (LOO) | 1.18 | 1.15 |
| b b̄ | whole multiplets (LMO) | 1.65 | 1.24 |
| c c̄ | whole multiplets (LMO) | 4.54 pooled; 1.16 median model | – |

The pooled c c̄ LMO value is dominated by a few models; the median model gives 1.16.

**Residual structure.** The Wald–Wolfowitz runs test on the fitted states gives p ≥ 0.64 for c c̄ in every
model. For b b̄ it gives p ≥ 0.02; two models are below 0.05 (B GI run smeared and C GI run (s free)). Only
those two show a drift pattern that would point to a missing term.

### 4.2 Decays: the held-out benchmark

![widths](figures/widths.png)

*Γ(model)/Γ(PDG) for every measured width. Open markers: LO (Van Royen–Weisskopf). Filled markers: NLO at
μ = M/2. Bars: the total error of the log-form test (theory, parametric and PDG), drawn as ratio × e^{±σ}.*

**The two-photon P-wave widths separate the spin treatments.** The ratio Γ_γγ(χ_c2)/Γ_γγ(χ_c0) does not depend
on the normalisation of the wave function.

- With first-order spin terms, ³P₀ and ³P₂ share one radial function, so the LO ratio is exactly 4/15 = 0.267.
  The code reproduces this in every first-order model, which checks the P-wave width code.
- With the spin terms in H (smeared A/B, all of C/D), the attractive ³P₀ spin–orbit and tensor forces contract
  the ³P₀ wave function. The ratio falls to 0.03–0.10, against the PDG value of 0.230 ± 0.017.
- Γ_γγ(χ_c0) itself is 1.6–2.1 × the PDG value with first-order spin terms, 4.9–10 × with smeared A/B, and
  13–17 × with C/D (13.0 × in C const (s free)).

**The leptonic widths of b b̄ separate the potentials.** The theory error is small here (⟨v²⟩ ≈ 0.1), so the
widths measure |R_nS(0)|² state by state. The screened running-coupling models (B APT, frozen, GI run, smeared
or not) underpredict Γ_ee(Υ(3S)) by 29–38 % at NLO, and the unscreened running-coupling A models by 21–29 %.
The constant-coupling models reproduce every b b̄ leptonic width within 1.1σ, and the C/D models within 1.9σ
(the worst is C GI run (s free), which overpredicts Υ(3S) by 61 %).

**The S–D mixed state ψ(3770).** Its leptonic width is a test of the sign fix. With the spin terms in H, the
tensor force mixes ³D₁ into the ³S₁ levels, and the width follows from the interference of Appendix "S–D
interference" of the paper. C const (s free) gives Γ_ee(ψ(3770)) = 0.35 keV and D GI run (s free) 0.35 keV,
against 0.262 ± 0.018 keV (PDG), 1.3 ×. The first-order A/B models, with no S–D mixing, give 0.02–0.03 keV.

**The c c̄ widths have large theory errors.** At μ = M/4, the one-loop factor for J/ψ → ee nearly vanishes, so
the c c̄ band reaches the edge of perturbative control.

**Posterior predictive p-values.** The decay ppp is computed in the linear form (`stats` sweep; the 14 runs with
S–D mixing in H recomputed after the sign fix). It is below the frequentist p in c c̄, most in the smeared
models: 0.02–0.11 against 0.15–0.52 (smeared A/B), 0.20–0.29 against 0.31–0.33 (C/D) and 0.26–0.36 against
0.34–0.46 (first order). In b b̄ it follows the frequentist p (0.0004–0.96 against 0.0005–0.97). The two differ for a
definite reason:

- The frequentist test puts the parametric error into the covariance V.
- The ppp scores each posterior draw against V_exp + V_theory alone. The parametric spread therefore counts
  as discrepancy.

Smeared models have large parametric width errors (χ_c0: 1.8–4.8 keV), so their ppp is lower. A `stats` run made
with an older width code would be shown as “–” (`tables.widths_agree`).

**Fitting the widths instead.** (Recomputed after the sign fix.) Fitting
the masses and widths together moves C const (s free) by at most
0.44σ (in s) and raises its c c̄ floor from 10.3 to 10.7 MeV; see
[`tables.md`](tables.md#masses-and-widths-fitted-together-study). The selection keeps the widths out of the
fit, so that the masses are not traded for the widths.

### 4.3 Bayesian inference

The posterior is computed for the parameters and σ_th together:

- prior flat in u, which is ln θ for positive parameters;
- prior flat in ln σ_th on [10⁻⁵, 0.05] GeV;
- the full Gaussian likelihood, including ln det V;
- 4 Metropolis chains, started at the mode.

| model | system | σ_th median [16 %, 84 %] (MeV) | Q-profile 68 % | ppp χ² | ppp max\|z\| | R̂ | n_eff |
|---|---|---|---|---|---|---|---|
| C const (s free) | c c̄ | 11.6 [8.1, 18.0] | [8.0, 17.3] | 0.51 | 0.51 | 1.049 | 90 |
| C const (s free) | b b̄ | 3.8 [2.9, 4.9] | [2.9, 4.8] | 0.52 | 0.43 | 1.026 | 153 |
| B APT | c c̄ | 19.1 [13.7, 28.5] | [13.6, 29.4] | 0.52 | 0.44 | 1.009 | 260 |
| B APT | b b̄ | 3.6 [2.8, 4.8] | [2.8, 4.8] | 0.50 | 0.51 | 1.009 | 468 |
| A APT smeared | c c̄ | 7.8 [5.6, 12.0] | [5.7, 12.3] | 0.50 | 0.51 | 1.016 | 374 |
| A APT smeared | b b̄ | 2.4 [1.9, 3.2] | [1.8, 3.2] | 0.51 | 0.57 | 1.002 | 652 |

- **Credible intervals.** The posterior σ_th intervals agree with the Q-profile intervals in every model.
- **ppp of χ².** With σ_th marginalised, the ppp of χ² is close to 0.5 by construction. It is not used as
  evidence for a model.
- **ppp of max|z|.** This tests single states. Its lowest value in the physical set is 0.29.
- **Convergence.** C GI run (s free) c c̄ (R̂ = 1.102) has **not converged**, and its posterior is not used.
  The degenerate fitted-μ_s models, outside the physical set, do not converge either: their posterior drifts to
  the σ_th prior bound.

## 5. Worked example: B APT, the best compromise

This section shows one model in full: B APT (screened Cornell potential, analytic running coupling, first-order
spin terms), the best compromise of the worst-failure rule (§3), which the figures and tables of §5–§7 feature.
(Up to v1.0.0 this section showed C const (s free), the best compromise of the count rule; its numbers are in
`tables.md` and `data/`.) The model is **not** a winner: its b b̄ decays fail the linear test (Holm p = 0.03),
mainly through Γ_ee(Υ(3S)).

**Parameters** (own floor; ± parametric error; α is the APT amplitude, σ the smearing width in GeV):

| | m_Q (GeV) | α | b (GeV²) | σ (GeV) | σ_th (MeV), Q-profile 68 % |
|---|---|---|---|---|---|
| c c̄ | 1.575 ± 0.094 | 1.78 ± 0.28 | 0.181 ± 0.033 | 1.70 ± 0.65 | 17.5 [13.6, 29.4] |
| b b̄ | 4.906 ± 0.009 | 1.520 ± 0.024 | 0.1977 ± 0.0041 | 4.8 ± 0.9 | 3.47 [2.8, 4.8] |
| joint (b shared) | – | – | 0.1973 ± 0.0041 | – | 16.3 / 3.46 |

- Sharing b between the systems is accepted: Δχ² = 0.36 for one parameter, p = 0.55.
- Sharing b and the APT amplitude is accepted too: Δχ² = 2.21 for two parameters, p = 0.33.

| | |
|---|---|
| ![spectrum ccbar](figures/spectrum_ccbar.png) | ![spectrum bbar](figures/spectrum_bbar.png) |

*Model against PDG. Box: ±√(σ_th² + σ_par² + σ_num²). Blue: fitted states. Orange: predicted states.*

![pulls](figures/pulls_best.png)

*Exact leave-one-out pulls for the fitted states, with the floor re-solved without each state. Prediction
pulls for the predicted states; the end bins collect |pull| > 4.*

**Predictions** (model − PDG, MeV; ± parametric):

| c c̄ | | b b̄ | |
|---|---|---|---|
| ψ(3770) | +1 ± 15 | Υ₂(1D) | −8 ± 2 |
| χ_c2(3930) | +10 ± 23 | χ_b1(3P) | −3 ± 3 |
| ψ(4040) | −13 ± 38 | χ_b2(3P) | −2 ± 3 |
| ψ(4160) | −113 ± 39 | Υ(4S) | +14 ± 4 |
| ψ(4415) | −146 ± 61 | Υ(10860) | −103 ± 6 |
| | | Υ(11020) | −63 ± 8 |
| **B_c⁺**, separate fits | −30 ± 33 | **B_c⁺**, joint b | −14 ± 15 |

The screening shows in the highest states: ψ(4160), ψ(4415), Υ(10860) and Υ(11020) come out 60–150 MeV low,
while Υ(4S) is within 14 MeV. The B_c errors are the 16–84 % half-spread of 100 parameter draws. They do not
include the systematic of interpolating between the two systems.

**Annihilation widths** (keV; NLO at μ = M/2, ± parametric ± theory; * = BR × total width):

| state | process | LO | NLO | PDG | NLO/PDG |
|---|---|---|---|---|---|
| η_c(1S) | γγ | 25.9 | 16.3 ± 3.0 ± 7.0 | 6.39 ± 0.46 | 2.56 |
| J/ψ | ee | 8.87 | 3.82 ± 1.1 ± 2.5 | 5.53 ± 0.099 | 0.69 |
| χ_c0(1P) | γγ | 3.87 | 3.94 ± 0.40 ± 0.91 | 2.43 ± 0.11 * | 1.62 |
| χ_c2(1P) | γγ | 1.03 | 0.483 ± 0.049 ± 0.25 | 0.559 ± 0.033 * | 0.86 |
| η_c(2S) | γγ | 7.33 | 4.89 ± 0.74 ± 1.6 | 2.04 ± 1.3 * | 2.40 |
| ψ(2S) | ee | 3.48 | 1.66 ± 0.34 ± 0.82 | 2.33 ± 0.039 | 0.71 |
| ψ(3770) (not fitted) | ee | 0.049 | 0.023 ± 0.004 ± 0.011 | 0.262 ± 0.018 | 0.09 |
| Υ(1S) | ee | 1.60 | 1.01 ± 0.043 ± 0.15 | 1.34 ± 0.018 | 0.76 |
| Υ(2S) | ee | 0.689 | 0.441 ± 0.015 ± 0.063 | 0.612 ± 0.011 | 0.72 |
| Υ(3S) | ee | 0.460 | 0.296 ± 0.009 ± 0.042 | 0.443 ± 0.008 | 0.67 |

With first-order spin terms the ψ(3770) is a pure D wave, so its leptonic width is a tenth of the measured one;
χ_c0 and χ_c2 share one radial function, and their width ratio is 4/15 exactly.

**Wave functions.** Each wave function is rebuilt from its logged Gaussian coefficients alone. The norm is 1 to
within 6.4 × 10⁻¹¹, and the radial nodes equal n in all 32 states of the audit. The figure shows the 68 %
parametric band from 40 parameter draws.

![wave functions](figures/wavefunctions.png)

## 6. Validity audit

Physics compared with references the fits never saw. Failures are kept.

| check | reference | result | verdict |
|---|---|---|---|
| 1S hyperfine, c c̄ | PDG 112.8 MeV | 121–128 MeV (medians by spin treatment); B APT 126.9 ± 20.4; C const (s free) 123.6 ± 7.2 | 1–2σ high |
| 1S hyperfine, b b̄ | PDG 61.7 MeV | 61–64 MeV; B APT 63.9 ± 4.5; C const (s free) 60.6 ± 1.8 | **pass** |
| 2S hyperfine, c c̄ | PDG 48.3 MeV | C const (s free) 37.7 ± 3.5 (parametric error only); smeared running-coupling A/B 46–51 | C const (s free) low |
| fine-structure ratio ρ, c c̄ | PDG 0.48 | 0.56 smeared, 0.66 GI, 0.76 first order (medians); 17 of 19 models above; A const smeared 0.41, B const smeared 0.32 | **fail** in most models |
| fine-structure ratio ρ, b b̄ | PDG 0.58 | 0.69–0.82 (medians); B const smeared 0.54, A const smeared 0.59 | **fail** in most models |
| cog − h, c c̄ | PDG 0.00 MeV | 0.2–16 MeV; 17 of 19 models above 5 MeV; C const (s free) 13.5 ± 3.4 | **fail** at PDG precision; pass at the declared error (gate 2f) |
| m_b − m_c (heavy-quark symmetry) | [3.342, 3.457] GeV | separate fits: 6 of 19 inside, median 3.332 ± 0.042; joint fits: median 3.382 ± 0.017 | separate fits low; joint fits **pass** |
| √b | lattice ≈ 0.44 GeV | medians 0.421 ± 0.018 (c c̄), 0.436 ± 0.004 (b b̄), 0.434 ± 0.004 (joint) | ensemble **pass**; A models low; B/D const high |
| wave functions from the log | norm = 1, nodes = n | 6.4 × 10⁻¹¹; 0 of 32 wrong | **pass** |
| ψ(3770) S–D mixing | Γ_ee(ψ(3770))/Γ_ee(ψ(2S)) | C const (s free): −0.1° ± 0.6° or +37.8° ± 0.6° (the two roots); tensor force alone 1.6° | the width is carried by the D-wave amplitude, not by a large mixing angle |
| Γ_γγ(χ_c2)/Γ_γγ(χ_c0) | PDG 0.230 ± 0.017 | first order: 4/15 exactly; spin terms in H: 0.03–0.10 | **fail** with the spin terms in H |
| \|R(0)\|² of η_c(1S) over J/ψ(1S) | 0.55, from the PDG Γ_γγ(η_c) and Γ_ee(J/ψ) with the models' own K factors and the PDG masses | 1.40–2.03 (median 1.71) in all 19 models | **fail** in every model |

**The η_c and J/ψ wave functions at the origin.** In spin mode `first` the smeared contact term is part of H, so
η_c(1S) and J/ψ(1S) do not share a wave function, and |R(0)|² of η_c over J/ψ can be read from the two widths
without any normalisation: Γ_γγ(η_c) ∝ 12e⁴|R_η(0)|²/M² and Γ_ee(J/ψ) ∝ 4e²|R_ψ(0)|²/M², both times their
QCD factors. With the PDG widths and masses and the same K_γγ = 0.63 and K_ee = 0.43 as the model rows, the
ratio must be about 0.55. All 19 physical models give 1.40–2.03 (median 1.71), 2.6–3.7 times too large, and their NLO Γ_γγ(η_c) is 2.3–4.1 times the PDG value. The required ratio is proportional to K_ee/K_γγ = 0.43/0.63 = 0.68, so it is an NLO statement. Both factors are known to be large beyond one loop: the order-α_s² coefficient of η_c → γγ is substantial and negative (Feng, Jia and Sang 2015; Czarnecki and Melnikov 2001), and that of J/ψ → ee is also sizeable (Beneke, Signer and Smirnov 1998; Czarnecki and Melnikov 1998). To reach the model values K_ee/K_γγ would have to rise to 1.7–2.5. Nothing we know points there, and every model is on the same side, but we did not compute the NNLO factors, so the audit measures the tension at NLO only. The audit is `validity.origin_ratio_rows` (`data/origin_ratio.csv`).

**The P-wave spin structure fails in most models.** Two patterns are common in c c̄:

- a 1P centre of gravity above h_c;
- a fine-structure ratio ρ above the PDG value.

Only the smeared constant-coupling models avoid both, and they fail other checks. A spin-orbit and tensor
structure from one-gluon exchange plus scalar confinement does not describe the c c̄ P waves at the level of
the data in any of the potentials and couplings studied here.

## 7. Diagnostics and studies

### 7.1 Truncation diagnostic

This is a diagnostic, not a grade. σ_a is the part of the first omitted kinetic term,
−⟨p⁴⟩(1/8m₁³ + 1/8m₂³), that the parameters cannot absorb. Over the A/B models:

- The median σ_a/σ_th is 1.19 (c c̄) and 0.91 (b b̄). The omitted p⁴ term alone is the size of the fitted
  floor.
- The coefficient λ of the misfit on that term is −0.44 (c c̄) and +0.49 (b b̄), each ± 0.3–0.5. The residuals
  are not the p⁴ term alone: the Darwin, orbit–orbit and 1/m potential terms are of the same order and are
  also omitted.

### 7.2 One accuracy scale for both flavours?

Take the floor of state i as κ·u_i and test whether one κ fits both flavours:

| u_i | median κ_c/κ_b | models rejected (of 19) |
|---|---|---|
| ⟨v²⟩_i | 0.97 | 0 |
| ⟨p⁴⟩_i/8m³ | 0.97 | 0 |
| uniform | – | 16 |

The theory error of a potential model scales with the heavy-quark velocity, as NRQCD power counting implies.

### 7.3 Joint fits

- **b shared.** Universality is accepted in 12 of 19 models. The median |B_c − PDG| falls from 28 MeV
  (separate fits) to 10 MeV (joint fit).
- **b and the coupling (A/B), or b and the smearing (C/D), shared.** Rejected in 7 of 15 models:
  - all smeared running-coupling models except B frozen smeared (p ≤ 0.03);
  - C const and D const.

The confining force is flavour-independent within the errors. The short-distance parameters of most smeared
and constant-coupling spin-in-H models are not.

### 7.4 Information criteria and nested tests

At the declared error, the information criteria disagree:

- AIC and BIC favour A APT smeared.
- AICc and the Laplace evidence favour D GI run (s free), with weights 0.81 and 0.64. It has the fewest
  parameters (p = 3).
- Pseudo-BMA and stacking of the LOO predictive density favour A APT smeared (0.83 and 0.67).

Of 132 Wilks tests at the declared error, 23 give p < 0.05, against about 7 expected by chance; 10 survive
Holm. Kendall τ between the fit criteria ranges from 0.24 to 1.0. B_c accuracy and above-threshold accuracy
are uncorrelated with every fit criterion (|τ| ≤ 0.33). These criteria rank the fit only. The selection rule
adds the absolute decay test and the physics constraints.

### 7.5 Cross-validation and overfitting

- **Repeated 4-fold cross-validation**, test RMS:
  - C const (s free): 24 MeV (c c̄; median 16) and 5.7 MeV (b b̄);
  - A APT smeared: 15 and 5.1 MeV.
- **Overfitting.** The observed/expected LOO inflation of C const (s free) is 1.12 (c c̄) and 1.08 (b b̄),
  against 1 for a correctly specified linearised model. There is no sign of overfitting.
- **Multiplets.** Leaving out whole multiplets is harder for C const (s free): 38 MeV in c c̄, against 18
  for A APT smeared.

### 7.6 Minimisers and basis

**Minimisers.** Levenberg–Marquardt from 9 starts ends more than 5 % above the final minimum in 40 of 160
system fits; Minuit2 from one start does so in 3 (B APT b b̄ among them: 21 MeV against 3.5 MeV). Every reported fit therefore starts from the best minimum
found by either minimiser, or by any model nested in it.

**Basis.** The basis converges at n = 37 to 0.1 MeV in 159 of 160 fits. The largest change from n = 73 to 145
is 0.40 MeV.

### 7.7 Limits of the potential description

![limits](figures/model_limits.png)

Out-of-sample misses, binned by r_rms:

- below the open-flavour threshold, they stay at the floor;
- above it, beyond about 1 fm, they reach 35–80 MeV in c c̄ and 38–45 MeV in b b̄.

The largest misses are beyond r_rms ≈ 1 fm. This is near the lattice string-breaking distance of 1.25 fm
(Bali et al., PRD 71, 114513 (2005)).

### 7.8 Semi-relativistic kinetic energy and state-dependent floors

Replacing p²/2m by √(p²+m²) − m in the A/B models changes the floors and the misses:

| quantity | change |
|---|---|
| c c̄ floor | +3 to +7 MeV |
| b b̄ floor | −0.3 to −2.0 MeV (A APT without smearing: 23.4 → 2.8 MeV) |
| above-threshold c c̄ misses, B models | −23 to −30 MeV |

A floor proportional to ⟨v²⟩ improves the LMO predictive density over a uniform floor: Σ elpd 146 against 58. A
floor proportional to ⟨p⁴⟩ improves LOO but worsens LMO.

## 8. Limitations

- **No coupled channels.** States above threshold are computed as pure q q̄ levels. The misses of 30–100 MeV
  there are the expected size of meson-loop shifts.
- **Low power in c c̄.** With 8 fitted states and 4 parameters, ν = 4, and the c c̄ mass test cannot reject a
  model whose σ_th is within a factor of about 2 of the declared error.
- **The declared error is an ensemble property.** A model that passes the mass test describes the masses as
  well as the ensemble does, not to the PDG precision.
- **The decay test was amended after the results were seen** (§2.3). The amendment is disclosed, can only add
  rejections, and all three verdicts are reported.
- **Width theory.** NLO only, with a scale band that reaches α_s ≈ 0.5 in c c̄. Relativistic corrections enter
  only through the ⟨v²⟩Γ error term.
- **Widths after the S–D sign fix.** Every sweep behind the regenerated tables was rerun, so all stored widths carry
  the corrected sign.
- **Global minimum.** Two minimisers and nested seeding give the best minima found, not provably global ones.
- **B_c.** The parameters are interpolated between the systems, or taken from the joint fit. Since v1.2.0 the
  largest shift of the mass under three alternative interpolation rules (linear in r, in ln r, in 1/r, r the reduced
  mass) is reported as `sigma_interp_GeV`: 50, 22, 77 and 2 MeV for the representatives A–D, against parametric errors
  of 9, 33, 14 and 6 MeV and misses of −39, −30, −26 and +2 MeV.

Not yet done ([`../../ROADMAP.md`](https://github.com/LeventKaanOguz/Quarkonium-System/blob/main/ROADMAP.md)):

- the log-form decay test and its posterior predictive check in the `qs fit` output;
- the one-loop hyperfine term and the one-loop potential for the running-coupling models;
- coupled channels above threshold.

Done in v1.2.0: a closure-free (momentum-space) evaluation of the Godfrey–Isgur sandwiches, `--gi-sandwich exact`: at
the published parameters it moves the four lowest levels of every channel by ≤ 0.03 MeV, so the closure is not a source
of error at the level of the model; and the one-loop short-distance potential for A/B (`--one-loop`).

## 9. Reproducing

```bash
cmake --preset release && cmake --build --preset release && ctest --preset release
build/release/qs sweep all --results results   # every sweep in order (about 6 h with 26 jobs; resumable)
build/release/qs report results                # results/qgem_sweep.root, docs/report/{figures,data,*.md}
```

- Every run writes its table to `results/<sweep>/<tag>.txt` and `<tag>.json`. The analysis reads only the JSON.
- The ROOT file has two trees: `fits`, one row per configuration and system, and `states`, one row per state.
- The selection is `src/analysis/selection.cpp` (`select_both`). It reads the `main`, `floor2` and `nested` sweeps.
