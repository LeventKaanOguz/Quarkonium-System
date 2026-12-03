# Potential models

Four families, all of the form "one-gluon exchange at short distance + confinement at long distance".

| model | kinetic energy | confinement | `--model` |
|---|---|---|---|
| A | \(p^2/2\mu\) | linear | Cornell with Breit–Fermi spin terms |
| B | \(p^2/2\mu\) | screened | |
| C | \(\sqrt{p^2+m_1^2}+\sqrt{p^2+m_2^2}\) | linear, smeared | Godfrey–Isgur |
| D | relativistic | screened, smeared | |

## Models A and B

With \(\kappa=\tfrac43\alpha_s\):

\[ V_{\rm A}(r)=-\frac{\kappa}{r}+b\,r+c,\qquad V_{\rm B}(r)=-\frac{\kappa}{r}+\frac{b}{\mu_s}\big(1-e^{-\mu_s r}\big)+c . \]

The screened form flattens at \(b/\mu_s\): light quark pairs created from the vacuum screen the colour charge. For
\(\mu_s\to0\) it returns to \(b\,r\).

### Spin dependence (Breit–Fermi)

!!! info "Primer: where spin terms come from"
    Expanding the interaction of two Dirac particles in \(v/c\) produces, at order \(v^2\), a spin–spin contact
    term, spin–orbit terms and a tensor force, exactly as in the fine and hyperfine structure of hydrogen. The
    Coulomb part behaves as the exchange of a vector particle (\(V_V\)), the confining part as a scalar (\(V_S\)).

\[ V_{\rm spin}=\underbrace{\frac{32\pi\alpha_s}{9m_1m_2}\,\delta^3(\mathbf r)\;\mathbf s_1\!\cdot\mathbf s_2}_{\text{contact}}
 +\underbrace{\Big[c_V\frac{V_V'}{r}-c_S\frac{V_S'}{r}\Big]\mathbf L\cdot\mathbf S}_{\text{spin–orbit}}
 +\underbrace{\frac{1}{12m_1m_2}\Big(\frac{V_V'}{r}-V_V''\Big)S_{12}}_{\text{tensor}} \]

with \(c_V=\frac1{4m_1^2}+\frac1{4m_2^2}+\frac1{m_1m_2}\), \(c_S=\frac1{4m_1^2}+\frac1{4m_2^2}\). For \(V_V=-\kappa/r\) the
tensor coefficient is \(\kappa/(4m_1m_2r^3)\). For unequal masses there is also
\(\frac14\big(m_1^{-2}-m_2^{-2}\big)\big[\frac{V_V'-V_S'}{r}\big]\mathbf L\cdot(\mathbf s_1-\mathbf s_2)\), which
mixes \({}^1L_L\) and \({}^3L_L\).

In a state \(\lvert(LS)J\rangle\) each angular operator is a number:

| operator | value | from |
|---|---|---|
| \(\mathbf s_1\cdot\mathbf s_2\) | \(-3/4\) (\(S=0\)), \(1/4\) (\(S=1\)) | \(\tfrac12[S(S+1)-\tfrac32]\) |
| \(\mathbf L\cdot\mathbf S\) | \(\tfrac12[J(J+1)-L(L+1)-S(S+1)]\) | \(J^2=(\mathbf L+\mathbf S)^2\) |
| \(S_{12}\), \(J=L+1\) | \(-2L/(2L+3)\) | \(S_{12}=6(\mathbf S\cdot\hat r)^2-2S^2\) |
| \(S_{12}\), \(J=L\) | \(2\) | |
| \(S_{12}\), \(J=L-1\) | \(-2(L+1)/(2L-1)\) | |
| \(\langle{}^3(J{-}1)_J\lvert S_{12}\rvert{}^3(J{+}1)_J\rangle\) | \(6\sqrt{J(J+1)}/(2J+1)\) | couples \({}^3S_1\) and \({}^3D_1\) |
| \(\langle{}^1L_L\lvert\mathbf L\cdot(\mathbf s_1-\mathbf s_2)\rvert{}^3L_L\rangle\) | \(\sqrt{L(L+1)}\) | |

\(S_{12}\) vanishes for \(S=0\) and for \(L=0\) diagonal elements. The tests check these numbers against an explicit
construction with Clebsch–Gordan coefficients.

### Smearing

A \(\delta\) function in the Hamiltonian has no ground state (the energy falls without limit as the basis gets
finer). It is smeared over a Gaussian of width \(1/\sigma\):

\[ \delta^3(\mathbf r)\to\rho_\sigma(r)=\frac{\sigma^3}{\pi^{3/2}}e^{-\sigma^2r^2} . \]

The smeared charge \(\rho_\sigma\) generates the potential \(-\kappa\,\mathrm{erf}(\sigma r)/r\), since
\(\nabla^2[-\kappa\,\mathrm{erf}(\sigma r)/r]=4\pi\kappa\rho_\sigma\). The engine offers three treatments:

| `--spin` | contact term | spin–orbit, tensor |
|---|---|---|
| `none` | – | – |
| `first` | smeared, in \(H\) | first order, \(c^TWc\) (finite for \(L\ge1\) with point-like \(1/r^3\)) |
| `smeared` | smeared, in \(H\) | built from the smeared potential, in \(H\), with coupled channels |

A smearing narrower than the finest Gaussian would be resolved by the basis, not by physics, so the engine refuses
\(\sigma r_1>1\) when the term is in \(H\).

### Running coupling

\(\alpha_s\) depends on the momentum transfer \(Q\). The potential is the Fourier transform

\[ V(r)=-\frac43\,\frac{2}{\pi}\int_0^\infty dq\,\frac{\sin qr}{qr}\,\alpha_s(q^2). \]

| `--running` | \(\alpha_s(Q^2)\) |
|---|---|
| `const` | \(\alpha_s\) |
| `gi` | \(\sum_{k=1}^3\alpha_k\,e^{-Q^2/4\gamma_k^2}\), shape of Godfrey and Isgur: \(\alpha=(0.25,0.15,0.20)\), \(\gamma=(\tfrac12,\tfrac{\sqrt{10}}2,\tfrac{\sqrt{1000}}2)\) GeV |
| `frozen` | \(\dfrac{4\pi}{\beta_0\ln[(Q^2+4M_g^2)/\Lambda^2]}\), finite at \(Q=0\) through a gluon mass \(M_g\) |
| `apt` | \(\dfrac{4\pi}{\beta_0}\Big[\dfrac1{\ln(Q^2/\Lambda^2)}+\dfrac{\Lambda^2}{\Lambda^2-Q^2}\Big]\) (analytic perturbation theory, Shirkov–Solovtsov) |

with \(\beta_0=11-\tfrac23n_f\). In each case the saturation value \(\alpha_s(0)\) is the fitted parameter and the
shape is fixed.

A sum of Gaussians in \(Q\) is special: each term transforms into \(\mathrm{erf}(\gamma_kr)/r\), and smearing it with
\(\sigma\) gives \(\mathrm{erf}(\tau_kr)/r\) with

\[ \frac1{\tau_k^2}=\frac1{\gamma_k^2}+\frac1{\sigma^2}. \]

So every matrix element stays analytic. The `frozen` and `apt` shapes are therefore approximated by a sum of
Gaussians on fixed ranges \(0.25\cdot2^k\) GeV, with non-negative weights summing to one, found by non-negative
least squares.

### Variants

- **Relativistic kinetic energy** (`--kinetic rel`): \(\sum_i(\sqrt{p^2+m_i^2}-m_i)\). With a point Coulomb term this
  operator is bounded below only for \(\kappa\le2/\pi\) (Herbst), so a smeared coupling is required.
- **One-loop static potential** (`--one-loop`):

    \[ V=-\frac{\kappa}{r}\Big[1+\frac{\alpha_s}{4\pi}\big(a_1+2\beta_0\gamma_E+2\beta_0\ln\mu r\big)\Big],
       \qquad a_1=\tfrac{31}3-\tfrac{10}9n_f. \]

## Models C and D: relativized

Godfrey and Isgur (1985) replace the non-relativistic expansion by operators that stay sensible at \(v\sim c\):

\[ H=E_1+E_2+F\,\tilde G\,F+\tilde S+H_{\rm contact}+H_{\rm tensor}+H_{\rm so},\qquad
   E_i=\sqrt{p^2+m_i^2},\quad F=\Big(1+\frac{p^2}{E_1E_2}\Big)^{1/2}. \]

\(\tilde G=-\tfrac43\sum_k\alpha_k\,\mathrm{erf}(\tau_kr)/r\) is the smeared vector potential, and \(\tilde S\) the
smeared confinement, for model C

\[ \tilde S(r)=b\,r\Big[\frac{e^{-\sigma^2r^2}}{\sqrt\pi\,\sigma r}+\Big(1+\frac1{2\sigma^2r^2}\Big)\mathrm{erf}(\sigma r)\Big]+c . \]

The smearing width depends on the masses:
\(\sigma^2=\sigma_0^2\Big[\tfrac12+\tfrac12\Big(\tfrac{4m_1m_2}{(m_1+m_2)^2}\Big)^4\Big]+s^2\Big(\tfrac{2m_1m_2}{m_1+m_2}\Big)^2\).

Every spin term is dressed with momentum factors
\(\Phi_\epsilon=\big(m_1m_2/E_1E_2\big)^{1/2+\epsilon}\), with a separate exponent \(\epsilon\) for the contact, tensor,
vector spin–orbit and scalar spin–orbit pieces; for example

\[ H_{\rm contact}=\Phi_c\Big[\frac{2}{3m_1m_2}\nabla^2\tilde G\Big]\Phi_c\;\mathbf s_1\cdot\mathbf s_2 . \]

The mass is the eigenvalue itself.

### Non-local operators

\(F\tilde GF\) is a function of \(p\), times a function of \(r\), times a function of \(p\). Each factor has an
analytic or quadrature matrix element, and the product is formed by inserting the identity of the basis
(*closure*) in orthonormal form, \([f\,W\,f]\approx[f]\,[W]\,[f]\). It converges with the basis. `--gi-sandwich exact`
instead carries \(f(p)R_i\) to position space with a Hankel transform and integrates numerically; it is slow and
serves to check the closure (`qs study gi-levels --sandwich exact`).

The parameter derivatives of C and D are central differences, since \(\theta\) enters inside the momentum
integrals.
