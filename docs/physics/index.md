# Physics and methods

These pages derive what the engine computes, at the level of a senior undergraduate: quantum mechanics,
linear algebra and basic statistics are assumed. Where an idea goes beyond that, a short *primer* box introduces it
first.

## The problem

A heavy quark \(Q\) and its antiquark are so heavy that, to a first approximation, they move slowly and interact
through a potential, like the electron and proton in hydrogen. The bound states are the **quarkonia**: charmonium
(\(\eta_c, J/\psi, \chi_{cJ}, \psi(2S), \dots\)) and bottomonium (\(\eta_b, \Upsilon, \chi_{bJ}, \dots\)).

!!! info "Primer: colour and confinement"
    Quarks carry a *colour* charge with three values; antiquarks carry anticolour. Observed hadrons are colour
    singlets. At short distance one gluon exchange gives an attractive Coulomb-like potential
    \(-\tfrac43\alpha_s/r\), where \(\tfrac43\) is the colour factor of a quark–antiquark singlet and \(\alpha_s\)
    the strong coupling. At long distance the energy of the colour field grows linearly, \(b\,r\): the quarks cannot
    be separated. \(b\approx0.18\ \mathrm{GeV}^2\) is the *string tension*.

In the centre-of-mass frame the non-relativistic Hamiltonian is

\[
H=\frac{p^2}{2\mu}+V(r)+V_{\rm spin},\qquad \mu=\frac{m_1m_2}{m_1+m_2},\qquad M=m_1+m_2+E ,
\]

with \(E\) an eigenvalue of \(H\) and \(M\) the meson mass. Everything the engine does for two bodies is

1. choose \(V\) ([potential models](models.md)),
2. turn \(H\psi=E\psi\) into a matrix problem ([Gaussian expansion](gem.md), [solving it](solving.md)),
3. adjust the parameters of \(V\) to the measured masses and say how well it worked
   ([fitting and statistics](statistics.md)),
4. test the wave functions against decay widths that were not fitted ([decays](decays.md)),
5. choose between models by a fixed rule ([selection](selection.md)),
6. and reuse the same potentials for [baryons and multiquarks](few-body.md).

## Notation

| symbol | meaning |
|---|---|
| \(l, S, J\) | orbital, spin and total angular momentum; states \(n\,{}^{2S+1}L_J\) |
| \(P=(-1)^{L+1}\), \(C=(-1)^{L+S}\) | parity and charge conjugation of \(q\bar q\) |
| \(R(r)\) | radial wave function, \(\psi=R(r)\,Y_{lm}\), \(\int_0^\infty r^2R^2\,dr=1\) |
| \(\theta\) | the vector of model parameters |
| \(\sigma_{\rm th}\) | the common model ("theory") error of the masses |
| \(\hbar=c=1\) | energies in GeV, lengths in GeV⁻¹ \(=0.19733\) fm |
