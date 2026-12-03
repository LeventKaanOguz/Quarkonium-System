# Potentials and spectra

Here you evaluate a model at fixed parameters, without any fit. The [request interface](../API.md) takes a JSON
object and returns one.

## A potential

```bash
echo '{"task":"potential","model":{"family":"AL1"},"particles":["c","c~"],"r":[0.5,1,2,4]}' \
  | ./build/release/qs run -
```

```json
{"central_GeV": [-1.76325, -1.1737, -0.75495, -0.29762],
 "spin_coefficient_GeV": [0.24290, 0.16984, 0.04060, 0.00013]}
```

The potential of the colour-singlet \(c\bar c\) pair is \(V(r) = \text{central} + (\mathbf s_1\cdot\mathbf s_2)\,
\times\) spin coefficient, with \(\mathbf s_1\cdot\mathbf s_2 = -3/4\) for spin 0 and \(+1/4\) for spin 1. The
spin term is a smeared contact interaction and dies off within a few GeV⁻¹.

## A spectrum

```bash
echo '{"task":"spectrum","model":{"family":"AL1"},"particles":["b","b~"],"L_max":2,"levels":3}' \
  | ./build/release/qs run -
```

Each entry of `states` carries `state`, `n`, `L`, `S`, `J`, `P`, `C`, `mass_GeV`, `rms_fm` and `weights` (the
probability of each partial wave of a coupled channel). `jm_degenerate: true` reminds you that the published
potentials of Semay and Silvestre-Brac have no spin-orbit or tensor force, so levels with the same \(L, S\) and
different \(J\) coincide.

## A fitted model at your own parameters

Models A and B take the parameters of a fit, per flavour:

```json
{"task": "spectrum",
 "model": {"family": "A", "running": "const", "spin": "first",
           "theta": {"c": {"m": 1.46701, "alpha_s": 0.53395, "b": 0.14855, "c": 0, "sigma": 1.13013, "mu_s": 0.1}}},
 "particles": ["c", "c~"], "L_max": 1, "levels": 2}
```

These are the numbers of [your first fit](first-fit.md), so the masses of the fitted states come back.

## Checking convergence yourself

Every request accepts a `basis`:

```json
"basis": {"n": 20, "r1": 0.05, "rmax": 15, "eta": 1e-12}
```

Increase `n` and watch the masses: because larger geometric sets with \(n \to 2n-1\) contain the smaller ones, each
level can only go **down** (the [Hylleraas–Undheim–MacDonald theorem](../physics/gem.md#excited-states)). If your
level still moves by more than you care about, you need a larger basis or different `r1`, `rmax`.

## Radial functions

The fit record stores, for every state, the coefficients of

\[ R_L(r) = \sum_n c_n\, N_{nL}\, r^L e^{-\nu_n r^2}, \qquad
   N_{nL}^2 = \frac{2\,(2\nu_n)^{L+3/2}}{\Gamma(L+3/2)} . \]

`examples/medium_dissociation.py` is a worked application: it rebuilds these functions from a record and asks at
which Debye screening mass each state of a quarkonium in a hot medium stops being bound.

```bash
python3 examples/medium_dissociation.py fit.json --out medium     # needs numpy, scipy, matplotlib
```
