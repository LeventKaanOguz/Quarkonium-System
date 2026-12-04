# The selection rule

Eighty configurations cannot be compared by looking at \(\chi^2\) values after the fact; there would always be a
way to prefer one's favourite. The rule was therefore written down before the final fits.

## Who competes

The **physical set**: configurations with \(c=0\), with spin terms, and with non-degenerate fits (Fisher condition
number below \(10^{10}\) for both systems), duplicates removed. In the v1.4 analysis these are 19 models.

## Gate 1: observables

Four Pearson tests at the declared mass error, all from one fit: the masses of \(c\bar c\) and of \(b\bar b\), and the
measured decay widths of both (which the fit never saw). Within each model the four p-values are
Holm-corrected; a model fails if any is below 0.05. The decay tests must pass both in \(\Gamma\) and in
\(\ln\Gamma\) ([why](decays.md#testing-the-widths); the logarithmic form was added after results were seen, and the
report says so).

## Gate 2: physics

| | check | requirement |
|---|---|---|
| a | the fit is not degenerate | Fisher condition number \(<10^{10}\) |
| b | the basis has converged | 0.1 MeV reached with \(n\le37\) |
| c | radial nodes | nodes \(=n\) for every state |
| d | quark masses | \(m_b-m_c\) inside the window set by the spin-averaged \(B\) and \(D\) mesons |
| e | string tension | \(\sqrt b\) compatible with \(0.44\pm0.04\) GeV (lattice QCD), both systems |
| f | P-wave spin structure | centre of gravity of \(\chi_{J}(1P)\) minus \(h(1P)\) within \(2\sigma\) of the data |
| g | non-relativistic expansion | \(\langle v^2\rangle<0.5\) for every fitted state |

Checks d–f allow \(2\sigma\) of the model's parametric error.

## Ranking

Among models that pass both gates the lowest \({\rm AIC}=\chi^2_{\rm masses}+\chi^2_{\rm decays}+2p\) wins. If none
passes, **there is no winner**; the model whose worst failed check is mildest (measured in standard deviations) is
reported as the *best compromise*, which is a different and weaker statement.

## The declared error

| `--rule` | mass error used |
|---|---|
| `pm` | Paule–Mandel error pooled over the physical set (v1.2) |
| `apriori` | the [truncation estimate](statistics.md#an-error-estimate-that-ignores-the-residuals) |
| `apriori_half`, `apriori_double` | half and twice it, as a sensitivity band |

## What came out (v1.4)

No model passes at the declared error **with the amended decay test**, which asks for both the linear and the
logarithmic form. The logarithmic form was added after the results had been seen, because the linear test cannot
reject an overprediction. With the linear form alone, as registered, three of the 19 physical models pass at the
declared error ([report §2.3](../report/REPORT.md) discusses the change). The best compromise is a screened model with a running coupling, but the
order among the leading few changes with the declared error, so it is not a preference. The details, with every
number, are in the [analysis report](../report/REPORT.md) and [the a-priori study](../report/apriori.md).

The conclusion is worth stating plainly: a failed test here is a measurement of what static potentials cannot do
(chiefly \(\Gamma_{\gamma\gamma}(\chi_{c0})\), some \(\Upsilon(nS)\) leptonic widths, and the string tension of the
unscreened or constant-coupling fits), not a defect of the code.
