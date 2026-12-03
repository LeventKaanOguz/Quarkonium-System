# The Gaussian expansion

The Gaussian Expansion Method (Kamimura; Hiyama, Kino and Kamimura, *Prog. Part. Nucl. Phys.* **51**, 223, 2003)
expands the wave function in Gaussians of many widths and applies the variational principle.

## Rayleigh–Ritz

Take \(N\) functions \(\phi_i\) and the trial state \(\psi=\sum_i c_i\phi_i\). The energy
\(E[c]=\langle\psi|H|\psi\rangle/\langle\psi|\psi\rangle = c^\dagger H c / c^\dagger S c\), with

\[ H_{ij}=\langle\phi_i|H|\phi_j\rangle,\qquad S_{ij}=\langle\phi_i|\phi_j\rangle . \]

Setting \(\partial E/\partial c_i^* = 0\) gives the **generalized eigenproblem**

\[ H c = E\,S c . \]

\(S\) is not the identity because Gaussians of different widths are not orthogonal.

## The basis

For each orbital angular momentum \(l\),

\[ R_i(r)=N_i\,r^l e^{-\nu_i r^2},\qquad \nu_i=\frac1{r_i^2},\qquad r_i=r_1q^{\,i-1},\qquad
   q=\Big(\frac{r_{\max}}{r_1}\Big)^{1/(n-1)} . \]

The ranges \(r_i\) form a **geometric progression**: dense at short distance, where the wave function and the
Coulomb potential vary fast, sparse far out. Only \(n, r_1, r_{\max}\) have to be chosen, and there is no
non-linear optimisation of individual widths.

All integrals reduce to one:

\[ \int_0^\infty r^{2s-1}e^{-ar^2}dr=\frac{\Gamma(s)}{2a^s}. \tag{1} \]

### Normalisation

\(\int r^2R_i^2dr=N_i^2\int r^{2l+2}e^{-2\nu_ir^2}dr=1\) with \(s=l+\tfrac32\), \(a=2\nu_i\):

\[ N_i^2=\frac{2\,(2\nu_i)^{l+3/2}}{\Gamma(l+3/2)} . \]

### Overlap

With \(a=\nu_i+\nu_j\), (1) gives \(S_{ij}=N_iN_j\Gamma(l+\tfrac32)/(2a^{l+3/2})\), and inserting the norms,

\[ \boxed{S_{ij}=\left(\frac{2\sqrt{\nu_i\nu_j}}{\nu_i+\nu_j}\right)^{l+3/2}} . \]

It depends only on the ratio \(\nu_i/\nu_j\), so for a geometric progression \(S\) is constant along diagonals. With
the default basis (\(q=1.172\)) neighbours overlap by 0.98: the functions are nearly linearly dependent, which
[the solver](solving.md) has to handle.

## Matrix elements

### Kinetic energy

Write \(r^le^{-\nu r^2}Y_{lm}=f\,g\) with \(f=e^{-\nu r^2}\) and \(g=r^lY_{lm}\), a harmonic function
(\(\nabla^2g=0\)). Then \(\nabla^2(fg)=g\nabla^2f+2\nabla f\cdot\nabla g\), with
\(\nabla^2f=(4\nu^2r^2-6\nu)f\) and \(\nabla f\cdot\nabla g=-2\nu l\,fg\). Hence

\[ p^2\,(fg)=\big[2\nu(2l+3)-4\nu^2r^2\big]fg . \]

Take the matrix element with \(\phi_i\) and use \(\langle i|r^2|j\rangle=S_{ij}\,(l+\tfrac32)/(\nu_i+\nu_j)\), which
follows from (1) and \(\Gamma(s+1)=s\Gamma(s)\):

\[ \boxed{\langle i|p^2|j\rangle = 2(2l+3)\,\frac{\nu_i\nu_j}{\nu_i+\nu_j}\,S_{ij}} . \]

It is symmetric in \(i,j\), as it must be.

### Powers, logarithms and Gaussians

For partial waves \(l, l'\) let \(\bar l=(l+l')/2\), \(a=\nu_i+\nu_j\). From (1),

\[ \langle i|r^k|j\rangle=N_iN_j\,\frac{\Gamma(s)}{2a^{s}},\qquad s=\bar l+\frac{k+3}{2}>0 . \]

\(k=-1\) is the Coulomb term, \(k=1\) the linear term, \(k=-3\) the spin–orbit and tensor terms (finite only for
\(\bar l\ge1\)). Differentiating with respect to \(k\) gives \(\ln r\):
\(\langle r^k\ln r\rangle = \langle r^k\rangle\,[\psi_0(s)-\ln a]/2\), with \(\psi_0\) the digamma function.
A Gaussian potential \(e^{-\beta r^2}\) just shifts \(a\to a+\beta\).

### The smeared Coulomb potential

\(\mathrm{erf}(\tau r)/r\) is the potential of a Gaussian charge cloud; it tends to \(1/r\) for \(\tau\to\infty\).
Use \(\mathrm{erf}(\tau r)/r=\frac{2}{\sqrt\pi}\int_0^\tau e^{-t^2r^2}dt\), exchange the integrals and apply (1):

\[ \Big\langle i\Big|\frac{\mathrm{erf}(\tau r)}{r}\Big|j\Big\rangle
 = \frac{N_iN_j\,\Gamma(\bar l+\tfrac32)}{\sqrt\pi}\,J_{\bar l+3/2},\qquad J_s=\int_0^\tau\frac{dt}{(a+t^2)^s}. \]

The integrals \(J_s\) obey a recursion. Differentiating \(t\,(a+t^2)^{-s}\),

\[ \frac{d}{dt}\Big[\frac{t}{(a+t^2)^s}\Big]=\frac{1-2s}{(a+t^2)^s}+\frac{2sa}{(a+t^2)^{s+1}}
\;\Rightarrow\; J_{s+1}=\frac{\tau(a+\tau^2)^{-s}+(2s-1)J_s}{2sa}, \]

starting from \(J_{1/2}=\mathrm{asinh}(\tau/\sqrt a)\) or \(J_1=\arctan(\tau/\sqrt a)/\sqrt a\). All terms are
positive, so the upward recursion is numerically stable.

The derivatives of the smeared potential that enter the spin terms, and the smeared linear and exponential
potentials, are evaluated analytically too, with series expansions where the closed forms cancel
([numerics](../code/numerics.md)).

### Functions of momentum

The Fourier transform of \(r^le^{-\nu r^2}Y_{lm}\) is again of the same form, proportional to
\(p^le^{-p^2/4\nu}Y_{lm}\). So for any \(f(p)\),

\[ \langle i|f(p)|j\rangle\propto\int_0^\infty p^{2l+2}e^{-\beta p^2}f(p)\,dp,\qquad
   \beta=\frac{\nu_i+\nu_j}{4\nu_i\nu_j}. \]

With \(x=\beta p^2\) the integral is \(\int x^{l+1/2}e^{-x}f(\sqrt{x/\beta})\,dx\), exactly what generalized
Gauss–Laguerre quadrature does. Fixing the constant by \(f=1\):

\[ \boxed{\langle i|f(p)|j\rangle=\frac{S_{ij}}{\Gamma(l+3/2)}\sum_kw_k\,f\big(\sqrt{x_k/\beta}\big)} . \]

This is how \(\sqrt{p^2+m^2}\) and the factors of the relativized models are computed.

## Excited states

The \(k\)-th eigenvalue of the \(N\)-dimensional problem is an **upper bound** to the \(k\)-th exact level, and it
can only decrease when functions are added (Hylleraas–Undheim–MacDonald theorem, a consequence of the min-max
principle: \(E_k=\min_{\dim V=k}\max_{\psi\in V}E[\psi]\), and enlarging the space only adds choices of \(V\)).
So one diagonalisation gives all radial excitations, each with a bound.

With \(n\to 2n-1\) at fixed \(r_1, r_{\max}\) the new geometric set contains the old one. The engine uses this to
measure its numerical error as \(\lvert M(2n-1)-M(n)\rvert\).

## Complex-range Gaussians

Highly excited states oscillate. Gaussians with complex range,
\(r^le^{-\eta(1+i\omega)r^2}\), oscillate too; their real and imaginary parts are added to the real set as two more
families of basis functions (Hiyama *et al.*). The integrals are the same formulas with complex exponents,
combined bilinearly. `qs study complex-levels` compares both bases at equal size.

## Reconstructing a wave function

\[ R(r)=\sum_ic_i\,N_i\,r^le^{-\nu_ir^2},\qquad R(r)\simeq r^l\sum_ic_iN_i\quad(r\to0). \]

For an S wave \(R(0)=\sum_ic_iN_i\); the decay widths need exactly such values at the origin.
