# Quarkonium-System

Heavy-quark spectroscopy with the **Gaussian Expansion Method** (GEM), written in C++23.

The engine solves potential models of hadrons made of quarks. For two bodies (charmonium \(c\bar c\), bottomonium
\(b\bar b\), the \(B_c\)) it fits four families of potential models to the Particle Data Group (PDG) masses, predicts
the states it did not fit and their annihilation widths, and compares the models statistically. For three to five
bodies it computes baryons, tetraquarks and pentaquarks in an \(L = 0\) correlated-Gaussian basis.

![Model minus PDG for bottomonium](report/figures/residuals_bbar.png){ width="720" }

## Where to start

| You want to | read |
|---|---|
| build it and run something | [Getting started](getting-started.md) |
| learn by doing | the tutorials, starting with [your first fit](tutorials/first-fit.md) |
| look up an option or a request key | [Commands](reference/commands.md), [Request interface](API.md), [Files and formats](reference/files.md) |
| follow the physics and derive the formulas | [Physics and methods](physics/index.md) |
| understand how the program was put together | [How the code was written](code/index.md) |
| know why the numbers can be trusted | [Validation](validation.md) |
| see the results | [Analysis report](report/REPORT.md) |

## What goes in, what comes out

```mermaid
flowchart LR
  P[(PDG SQLite)] --> F
  S[config/*.states<br/>which state is which level] --> F
  O[model, coupling,<br/>spin treatment] --> F
  F[qs fit] --> T[text report]
  F --> J[JSON run record]
  J --> W[qs sweep: every model] --> A[qs selection<br/>qs report]
  A --> R[tables, figures,<br/>selected model]
  M[model + quarks] --> Q[qs few / qs run] --> B[baryon and<br/>multiquark levels]
```

## Conventions used everywhere

- Natural units \(\hbar = c = 1\). Energies and masses are in **GeV**, lengths in **GeV⁻¹**
  (\(1\ \mathrm{GeV}^{-1} = 0.19733\) fm). Printed tables quote differences in MeV and widths in keV.
- \(S\) is the total quark spin, \(L\) the orbital angular momentum, \(J\) the total, written
  \({}^{2S+1}L_J\) (`3P2` is \(S=1\), \(L=1\), \(J=2\)).
- The radial quantum number \(n\) counts from 0 inside the code and from 1 in printed state names (`3S1(2)` is the
  second \({}^3S_1\) level, the \(\psi(2S)\)).

## Citing

Altuğ Özpineci and Levent Kaan Oğuz. The citation data are in
[`CITATION.cff`](https://github.com/LeventKaanOguz/Quarkonium-System/blob/main/CITATION.cff); the code is released
under the MIT license.
