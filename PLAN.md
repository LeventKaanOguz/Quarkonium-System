# QuarkStructures v2 — plan (2026-12-02)

Decisions of Levent Kaan Oğuz, recorded so that every later session starts from them.

## Public structure

| Repository | Content | Authors |
|---|---|---|
| `QuarkStructures` (this repo, renamed from Quarkonium-System) | the engine: one code for 2–5 bodies, fits, reports | Oğuz, Özpineci |
| `lko_QuarkStructures_Mesons` | paper: mesons (the v1.x paper, updated) | Oğuz, Özpineci |
| `lko_QuarkStructures_Baryons` | paper: baryons | Oğuz, Özpineci |
| `lko_QuarkStructures_Tetraquarks` | paper: tetraquarks (and pentaquarks) | Oğuz, Özpineci |
| `lko_QuarkStructures_correlatedGaussian` | the combined research notes (one PDF): conventions, unified Hamiltonian, all configurations up to hexaquarks, correlated Gaussians and their numerical linear algebra, algorithms, Wolfram checks; written to arXiv standard (physics.comp-ph / hep-ph) | Oğuz |

The paper repos are linked to Overleaf: push to GitHub, then Overleaf → Menu → GitHub → Pull. The v1.x tags keep every
published number reproducible.

## Physics scope

- Sectors: light (u, d), strange, charm, bottom; mesons, baryons, tetraquarks (QQq̄q̄, QQ̄qq̄), pentaquarks.
- Derivations up to hexaquarks; numerics for N = 2, 3, 4, 5.
- Models: our A–D refitted **globally** (all sectors, mesons and baryons in one fit) side by side with the published
  Semay–Silvestre-Brac family (AL1, AL2, AP1, AP2; "AL1N" to be identified). Physical constraints as nested tests:
  flavour-blind b and c, running α_s(μ) instead of free couplings, quark masses shared by mesons and baryons, smearing
  tied to the reduced mass.
- Errors: σ_th (declared from the truncation, used for grades) **and** σ_PM (Paule–Mandel, from the residuals: the
  measured accuracy), every fit at both.
- Observables: masses; EM and annihilation widths; ³P₀ strong decays; coupled-channel mass shifts; resonances by
  complex scaling with complex-range Gaussians.
- Fit design: masses only, widths only, both; every subset when a fit has ≲ 10 observables, structured families
  otherwise (leave-one-out, leave-one-multiplet-out, below vs above threshold). Every fit is kept and shown, also when it
  does not converge or its residuals are large (flagged, never dropped).

## Phases (each ends in a release)

| Phase | Content |
|---|---|
| P0 | Cleanup; rename; one engine for 2–5 bodies (two-body solver and `few` behind one model layer); one run record and one report layout (state, J^PC, data, pull, σ_th, σ_PM, convergence flag); parity with v1.4 to round-off |
| P1 | Notes I–III in the CG repo: conventions, unified Hamiltonian, all configurations, CG theory and numerical LA, algorithm diagrams, Wolfram checks |
| P2 | Complex-range CG; same-basis thresholds; channel-targeted bases; CSM with complex-range functions; T_cc, T_bc |
| P3 | ³P₀ decays, coupled channels; fit framework (subsets, σ_th and σ_PM) |
| P4 | Global fits of A–D and the AL/AP family; constraint tests |
| P5 | Multiquark systems with every model |
| P6 | Papers: Mesons updated throughout; Baryons, Tetraquarks drafted; CG notes completed |

## Compute

Long sweeps run on Levent's machines (laptop, or the group server), launched by scripts of this repo that resume
where they stopped and write one JSON per run; results come back through a results branch or a connected folder.
The cloud session (2 cores) builds, tests and analyses.
