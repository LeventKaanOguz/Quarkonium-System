# Audit log (v1.3.0)

What was checked for v1.3.0, by which independent route, and with what outcome. A check is an independent route
to the same number (a different method, a different program, or a symbolic derivation), not a rereading of the code.
"Open" means not resolved; it is stated, not hidden.

## Statistics

| item | check | outcome |
|---|---|---|
| Declared mass error (Paule–Mandel pooled, v1.0–v1.2) | Is it data manipulation? With σ_exp ≪ σ_th it is σ² = RSS/(N − p), the regression estimate of the residual variance (E[ΔᵀΔ] = σ² tr(1 − P) = σ²(N − p)). It leaves the data untouched and, with a uniform floor, does not move θ̂. | Not manipulation, but the mass grade at it is relative to the ensemble (Σχ²/Σν = 1 by construction). **Replaced** in v1.3.0 by the a-priori floor. |
| A-priori declared error (v1.3.0) | Built from the truncation residuals R only. `analysis/test_apriori.py`: closure (400 synthetic models, recovers σ within 3 %), the RSS/ν limit to 10⁻⁹, invariance when every PDG and model mass is shifted by 250 MeV. | pass |
| Physics vs residual estimate | Pooled truncation floor 15.91 / 3.32 MeV against Paule–Mandel 13.30 / 3.87 MeV (c c̄ / b b̄). | Agree within 17 %: the data-estimated floor is the size of the omitted relativistic physics. In b b̄ the misfit is 14 % above the p⁴ term alone (other O(v²) terms). |
| Robustness of the verdicts | Every model of the physical set refitted at ½×, 1×, 2× the declared error (114 fits). | Masses: 3 / 16 / 19 of 19 pass; everything: 0 / 0 / 3. The best compromise among the screened models is not stable (three within 0.25σ). |
| Degrees of freedom | The floor of v1.0–v1.2 was pooled over 19 models (one parameter for Σν = 78 and 173), so the dof it costs is negligible; its problem was circularity, not dof. The a-priori floor costs none. | pass |

## Formulas (symbolic or high-precision checks, Wolfram Language)

`docs/audit/smearing_formulas.wl` (run with `wolframscript -file`):

| formula | route | outcome |
|---|---|---|
| smeared linear potential r̃(r) (paper, App. smearing) | direct 3D Gaussian convolution, `Integrate`, `FullSimplify` | identical (difference 0) |
| its derivative r̃′(r) | `D` of the closed form | identical |
| smeared Coulomb erf(σr)/r | convolution of 1/r | identical |
| smeared screened exponential, stable erfcx form | convolution by `NIntegrate` at 30 digits, four points (r from 0.05 to 7.5 GeV⁻¹, μ_s from 0.1 to 1.2 GeV, σ from 0.8 to 3 GeV) | relative difference < 2·10⁻²⁴ |
| its derivative | 40-digit central difference | relative difference < 2·10⁻¹⁶ (O(h²)) |

## Annihilation widths (against the literature)

| quantity | code (`src/obs/observables.cpp`) | literature | outcome |
|---|---|---|---|
| Γ_ee (³S₁), LO | 4α²e_Q²\|R(0)\|²/M² | Van Royen–Weisskopf (16πα²e_Q²\|ψ(0)\|²/M², \|ψ(0)\|² = \|R(0)\|²/4π) | agree |
| Γ_γγ (¹S₀), LO | 12α²e_Q⁴\|R(0)\|²/M² | Kwong, Mackenzie, Rosenfeld, Rosner, PRD 37, 3210 (1988) | agree |
| Γ_γγ (³P₀, ³P₂), LO | 27 and 36/5 · e_Q⁴α²\|R′(0)\|²/m_Q⁴ | Barbieri, Gatto, Kögerler, PLB 60, 183 (1976) | agree |
| Γ_ee (³D₁), LO | 25e_Q²α²\|R″(0)\|²/(2m_Q⁴M²) | Novikov et al., Phys. Rept. 41, 1 (1978) | agree |
| NLO factors | ee and ³P₂: 1 − 16α_s/3π; ¹S₀: 1 − (20 − π²)α_s/3π; ³P₀: 1 + (π²/3 − 28/9)α_s/π | Barbieri et al. (1979–81); Kwong et al. (1988) | agree |
| decay constant | f² = 3\|R(0)\|²/(πM) | f² = 12\|ψ(0)\|²/M | agree |
| S–D interference sign | fixed in v1.1.0, four independent checks (`analysis/test_sd_sign.py`) | – | pass (v1.1.0) |

## Numerics and toolchain

| item | check | outcome |
|---|---|---|
| Eigen version | The whole suite built and run with Eigen 3.4.1 (cloud workspace) and with Eigen 5 (CI, Arch Linux). | 115 / 115 pass with both |
| GI sandwiches: closure vs exact (Hankel table) | `qgem_study gi-levels` both ways (v1.2.0 archive) | The four lowest radial levels of every channel agree to 0.03 MeV; the difference grows to 2 MeV at the 8th F-wave level. |

## Open

- **GI 1S levels 6–9 MeV below the published BGS/GM tables.** Ruled out: our basis (converged to 0.01 MeV), the closure
  approximation of the f(p)W(r)f(p) sandwiches (exact evaluation identical). Not resolved: which GI conventions the
  published calculations used for the smeared contact term and its relativistic factors, which act mostly on the 1S
  states; this needs the original papers side by side. It does not affect any fitted result (the models are fitted,
  not taken from the tables).
- **An independent momentum-space solver for Models C/D** (planned since v1.2.0) is not written yet; C/D still rest on
  one solver with two evaluations of the sandwiches.
