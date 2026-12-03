# Decays

Decay widths probe the wave function itself, mostly at the origin. They are **not** fitted by default, which makes
them an independent test.

## Annihilation into \(e^+e^-\)

A bound state is a superposition of free pairs with small relative momentum; annihilation happens when the two
quarks meet, with rate \(\Gamma=\lvert\psi(0)\rvert^2\,(\sigma v)\), where \(\sigma v\) is for free quarks at rest.

For one colour of quark with charge \(e_Q\) annihilating into massless \(e^+e^-\) through a virtual photon, the
spin-averaged result is \(\sigma v=\pi\alpha^2e_Q^2/m^2\). Only the spin triplet (3 of 4 spin states) couples to a
photon, so for the triplet \(\sigma v\) is \(4/3\) of the average; the colour singlet
\(\frac1{\sqrt3}\delta_{ab}\) brings a factor \(N_c=3\). With \(M\simeq2m\) and \(\lvert\psi(0)\rvert^2=\lvert R(0)\rvert^2/4\pi\):

\[ \boxed{\Gamma({}^3S_1\to e^+e^-)=\frac{4\alpha^2e_Q^2}{M^2}\,\lvert R(0)\rvert^2} \qquad\text{(Van Royen–Weisskopf).} \]

The same reasoning for the singlet into two photons (\(\sigma v=4\pi\alpha^2e_Q^4/m^2\) per colour) gives
\(\Gamma({}^1S_0\to\gamma\gamma)=12\alpha^2e_Q^4\lvert R(0)\rvert^2/M^2\).

## Higher partial waves

For \(L>0\), \(R(0)=0\) and the rate is set by derivatives:

| decay | width |
|---|---|
| \({}^3P_0\to\gamma\gamma\) | \(27\,\alpha^2e_Q^4\lvert R'(0)\rvert^2/m^4\) |
| \({}^3P_2\to\gamma\gamma\) | \(\frac{36}5\,\alpha^2e_Q^4\lvert R'(0)\rvert^2/m^4\) |
| \({}^3D_1\to e^+e^-\) | \(25\,\alpha^2e_Q^2\lvert R''(0)\rvert^2/(2m^4M^2)\) |

## S–D interference

The tensor force mixes \({}^3S_1\) and \({}^3D_1\), and the two amplitudes add *coherently*:

\[ \Gamma_{ee}=\frac{4\alpha^2e_Q^2}{M^2}\,A^2,\qquad A=R_S(0)-\frac{5}{2\sqrt2\,m^2}\,R_D''(0). \]

The relative sign depends on phase conventions (here Condon–Shortley, with
\(\langle{}^3D_1\lvert S_{12}\rvert{}^3S_1\rangle=+\sqrt8\)). Pure states reproduce the two formulas above. An error
in this sign was found and fixed in v1.1.0; `tests/test_sd_sign.cpp` now derives it independently by numerical
integration of the Dirac current.

## QCD corrections and theory error

One gluon loop multiplies the leading result:

| process | factor |
|---|---|
| \(e^+e^-\) | \(1-\dfrac{16\alpha_s}{3\pi}\) |
| \({}^1S_0\to\gamma\gamma\) | \(1-\dfrac{(20-\pi^2)\alpha_s}{3\pi}\) |
| \({}^3P_0\to\gamma\gamma\) | \(1+\Big(\dfrac{\pi^2}3-\dfrac{28}9\Big)\dfrac{\alpha_s}{\pi}\) |
| \({}^3P_2\to\gamma\gamma\) | \(1-\dfrac{16\alpha_s}{3\pi}\) |

\(\alpha_s\) is the \(\overline{\rm MS}\) coupling at \(\mu=M/2\) (two-loop running from \(\alpha_s(M_Z)=0.1180\)). For
\(e^+e^-\) in charmonium the correction is more than 50 %, so the error is large. It is taken as half the spread
for \(\mu\) between \(M/4\) and \(M\), added in quadrature to \(\langle v^2\rangle\,\Gamma_{\rm NLO}\), the expected size of
relativistic corrections.

## Testing the widths

\(\chi^2=\sum[(\Gamma_{\rm PDG}-\Gamma_{\rm NLO})/\sigma]^2\) has a flaw: the theory error grows with the
*prediction*, \(\sigma=f\,\Gamma_{\rm NLO}\), so an enormous overprediction gives a pull of at most \(1/f\). The
analysis therefore also tests \(\ln(\Gamma_{\rm PDG}/\Gamma_{\rm NLO})\), with the scale error fully correlated within
one type of correction factor, and requires both forms to pass.

## Radiative transitions

The engine also provides electric and magnetic dipole widths (`src/obs`):

\[ \Gamma_{E1}=\frac43\,C_{fi}\,\alpha\,\langle e\rangle^2k^3\,\lvert\langle f\lvert r\rvert i\rangle\rvert^2,\qquad
   \Gamma_{M1}=\frac43\,\frac{\alpha\,e_Q^2}{m^2}\,k^3\,\lvert\langle f\lvert j_0(kr/2)\rvert i\rangle\rvert^2 \]

(the M1 formula for \(n^3S_1\to n'^1S_0\)), with photon energy \(k=(M_i^2-M_f^2)/2M_i\) and
\(C_{fi}=\max(L,L')(2J'+1)\left\{\begin{smallmatrix}L'&J'&S\\J&L&1\end{smallmatrix}\right\}^2\).
