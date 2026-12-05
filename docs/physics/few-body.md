# Baryons and multiquarks

## Jacobi coordinates

For \(N\) particles one removes the centre of mass with \(N-1\) relative vectors \(\xi_k\), for example
\(\xi_1=\mathbf r_1-\mathbf r_2\), \(\xi_2=\mathbf R_{12}-\mathbf r_3\), \(\dots\), where \(\mathbf R_{12}\) is the centre of
mass of the first two. In such coordinates the internal kinetic energy is diagonal,
\(T=\sum_k\pi_k^2/2\mu_k\), with \(\mu_k\) the reduced mass of the two clusters that \(\xi_k\) joins.

Different trees describe different clusterings well: \((q_1q_2)\,\bar q_3\,\bar q_4\) chains (type K),
\((q_1q_3')(q_2q_4')\) two-pair arrangements (type H), and for five bodies baryon–meson (BM) and
diquark–diquark–antiquark (DD) trees. The basis uses all of them together (*rearrangement channels*).

## Correlated Gaussians

With all orbital angular momenta zero, every basis function of every channel is a Gaussian in the whole vector
\(\xi=(\xi_1,\dots,\xi_{n})\), \(n=N-1\):

\[ \phi_A(\xi)=\exp\!\big(-\tfrac12\xi^TA\,\xi\big),\qquad A \text{ symmetric, positive definite.} \]

A product of Gaussians in another tree, \(\exp(-\sum_k\xi'^2_k/r_k^2)\) with \(\xi'=T\xi\), is the same thing with
\(A=T^T{\rm diag}(2/r_k^2)T\). So all channels live in one formula.

### Overlap and kinetic energy

With \(C=A+B\), the \(3n\)-dimensional Gaussian integral gives

\[ \boxed{\langle\phi_A\vert\phi_B\rangle=\Big(\frac{(2\pi)^n}{\det C}\Big)^{3/2}} . \]

For the kinetic energy integrate by parts and use \(\nabla_k\phi_A=-(A\xi)_k\phi_A\):

\[ \langle\phi_A\vert T\vert\phi_B\rangle=\sum_k\frac1{2\mu_k}\int\nabla_k\phi_A\cdot\nabla_k\phi_B
 =\langle\phi_A\vert\phi_B\rangle\sum_k\frac{\langle(A\xi)_k\cdot(B\xi)_k\rangle}{2\mu_k}. \]

Under the normalised weight \(\phi_A\phi_B\) the vector \(\xi\) is Gaussian with covariance \(C^{-1}\) in each
Cartesian direction, so the average is \(3\,(AC^{-1}B)_{kk}\):

\[ \boxed{\frac{\langle T\rangle}{\langle\phi_A\vert\phi_B\rangle}=\frac32\sum_k\frac{(AC^{-1}B)_{kk}}{\mu_k}} . \]

### Any pair potential

A pair separation is a linear combination, \(\mathbf r_{ij}=w_{ij}^T\xi\). Under the same Gaussian weight it is itself
a Gaussian 3-vector with variance \(w^TC^{-1}w\equiv1/c\) per direction. Therefore **every** pair potential reduces
to a one-dimensional integral,

\[ \frac{\langle\phi_A\vert f(r_{ij})\vert\phi_B\rangle}{\langle\phi_A\vert\phi_B\rangle}
 =4\pi\Big(\frac c{2\pi}\Big)^{3/2}\int_0^\infty r^2f(r)\,e^{-cr^2/2}\,dr\equiv\langle f\rangle_c . \]

For example \(\langle1/r\rangle_c=\sqrt{2c/\pi}\). Powers, \(\mathrm{erf}(\tau r)/r\), Gaussians, exponentials and
Yukawa forms are analytic (or reduce to stable recursions).

## Colour and spin

Each quark has 3 colour and 2 spin states; an \(N\)-quark spin–colour state is an explicit vector in
\(\mathbb C^{3^N}\otimes\mathbb C^{2^N}\), built with Clebsch–Gordan coefficients. Operators
\(\boldsymbol\lambda_i\cdot\boldsymbol\lambda_j\) and \(\boldsymbol\sigma_i\cdot\boldsymbol\sigma_j\) are Kronecker
products of Gell-Mann and Pauli matrices. Nothing is tabulated by hand.

| system | colour singlets |
|---|---|
| \(q\bar q\) | 1 |
| \(qqq\) | 1 (\(\epsilon_{abc}\)) |
| \(qq\bar q\bar q\) | \(\bar3_{12}3_{34}\), \(6_{12}\bar6_{34}\) |
| \(q\bar qq\bar q\) | \(1_{12}1_{34}\), \(8_{12}8_{34}\) |
| \(qqqq\bar q\) | \(1\,1\), \(8(\bar3)\,8\), \(8(6)\,8\) |

### The colour factor

Every pair interacts with the meson potential times \(-\tfrac3{16}\boldsymbol\lambda_i\cdot\boldsymbol\lambda_j\). With
\(\boldsymbol\lambda=2\mathbf T\) and the Casimir values \(C(1)=0\), \(C(3)=C(\bar3)=\tfrac43\), \(C(6)=\tfrac{10}3\),
\(C(8)=3\):

\[ \boldsymbol\lambda_i\cdot\boldsymbol\lambda_j=4\,\mathbf T_i\cdot\mathbf T_j=2\,\big[C(\text{pair})-C_i-C_j\big]. \]

So the factor is 1 for a \(q\bar q\) singlet (by construction), \(\tfrac12\) for two quarks in \(\bar3\) (attractive)
and \(-\tfrac14\) in \(6\) (repulsive).

!!! info "Primer: is the pair-wise colour force right?"
    It is a model assumption: exact for one-gluon exchange, but only a prescription for the confining part, which
    in QCD may form Y-shaped or flux-tube configurations. It is the standard choice and the one the published
    potentials were fitted with.

## The Pauli principle

Identical quarks must be antisymmetric under exchange of position, spin and colour together. Let
\(\mathcal A\) be the antisymmetriser (a projector: \(\mathcal A^2=\mathcal A=\mathcal A^\dagger\)). Since
\([H,\mathcal A]=0\),

\[ \langle\mathcal Au\vert H\vert\mathcal Av\rangle=\langle u\vert H\,\mathcal Av\rangle , \]

so the permutations need to act only on the ket. Functions that \(\mathcal A\) annihilates are dropped; the rest
may be linearly dependent, which the canonical orthogonalisation removes. A light pair in an isospin-0 state is
already antisymmetric in flavour, so its space–spin–colour part is symmetric.

## The basis

1. For every rearrangement channel, a geometric set of ranges in each Jacobi coordinate (`--basis`,
   `--rmax-cluster` for the coordinate between the clusters).
2. Optionally `--random N` fully correlated Gaussians \(\exp(-\sum_{i<j}r_{ij}^2/b_{ij}^2)\) with
   \(b_{ij}\) drawn log-uniformly with a fixed seed. They add angular correlations that the \(l=0\) channel
   functions miss.

The restriction to total \(L=0\), built from Gaussians without angular factors, means there are no spin–orbit or
tensor contributions and no orbital excitations.

## Selecting the basis

A fixed set of ranges spends most of its functions where the wave function does not need them, and the cost grows
as the cube of their number. `--select N` instead *chooses* `N` further Gaussians for the lowest level, in the
manner of the stochastic variational method (Kukulin and Krasnopol'sky; Varga and Suzuki): draw a pool of random
candidates (fully correlated ones, and products of Gaussians in random Jacobi trees), score each by how far it
would lower the level, keep the best few, repeat.

The scoring is cheap. Keep the current basis as orthonormal eigenvectors with energies \(E_k\). A candidate brings a
handful of new functions (one per spin–colour state); after removing their parts inside the current span and
orthonormalising them, they couple to the eigenvectors through a matrix \(w\) and among themselves through \(h\):

\[ H'=\begin{pmatrix}{\rm diag}\,E & w\\ w^T & h\end{pmatrix}. \]

For \(\lambda<E_0\) write the block factorisation of \(H'-\lambda\): its first block is positive, so by Sylvester's law
of inertia (the number of negative eigenvalues survives a congruence) \(H'\) has an eigenvalue below \(\lambda\)
exactly when the small *Schur complement*

\[ M(\lambda)=h-\lambda-w^T({\rm diag}\,E-\lambda)^{-1}w \]

has a negative eigenvalue. A bisection in \(\lambda\) on this few-by-few matrix therefore gives the exact new
lowest level of every candidate without diagonalising anything large.

Nothing about the variational principle changes. The selected Gaussians are ordinary basis functions, the final
problem is solved from scratch, and its levels are upper bounds. The choice of functions is random but seeded;
a different seed gives a slightly different basis, and the spread between seeds is a useful measure of how far
from converged the result is. Only the lowest level is targeted: excited levels gain whatever the same functions
happen to give them.

Two details matter in practice. A quarter of every pool after the first round is drawn near the last round's
winners (each range times a log-normal factor), and these neighbours are not confined to the window `--select-range`:
near a threshold, where the wave function is diffuse, the selected ranges can drift well beyond `rmax`. That is
allowed (it is still a variational basis) but it means the window does not bound the basis. And because only the
lowest level is scored, a level above it is not converged by the selection; check it with a larger `--select` or a
different seed.

## Thresholds

A multiquark is bound only if it lies below the lightest pair of hadrons with its quantum numbers, **computed with
the same potential and a converged basis**. Because the variational energy is an upper bound, a negative
difference proves binding within the model; a positive one proves nothing.

## Resonances

!!! info "Primer: complex scaling"
    Rotate every coordinate, \(r\to re^{i\theta}\). The Hamiltonian becomes
    \(H(\theta)=e^{-2i\theta}T+V(re^{i\theta})\), no longer Hermitian. A theorem (Aguilar, Balslev, Combes) states
    that bound-state energies do not move, each continuum rotates by \(-2\theta\) about its threshold, and a
    resonance appears as a fixed complex eigenvalue \(E_R-i\Gamma/2\).

`--csm theta` returns these eigenvalues. A candidate is believable when it stays put as \(\theta\) and the basis
change. The companion test, *stabilisation*, stretches the cluster–cluster coordinate: scattering states slide
down, a resonance forms a plateau.
