# Commands

Every command is a subcommand of `qs` (`build/release/qs`).

| command | purpose |
|---|---|
| [`qs fit`](#qs-fit) | fit a potential model to quarkonium masses |
| [`qs few`](#qs-few) | baryons, tetraquarks, pentaquarks |
| [`qs study`](#qs-study) | evaluations at given parameters |
| [`qs run`](#qs-run) | one JSON [request](../API.md) |
| [`qs sweep`](#qs-sweep) | the fits of every model configuration |
| [`qs selection`](#qs-selection) | the model-selection rule |
| [`qs report`](#qs-report) | tables, figures, ROOT file |
| [`qs multiquark`, `qs al1`](#qs-multiquark-qs-al1) | batch few-body runs |
| `qs version`, `qs help` | |

## qs fit

```text
qs fit [options]
```

Fits charmonium and bottomonium separately, predicts the remaining states, the widths and the \(B_c\), and prints a
report. Units in options: GeV, except `--floor` and `--nested-check`, which take MeV.

### Model

| option | default | meaning |
|---|---|---|
| `--model A\|B\|C\|D` | `A` | Cornell + Breit–Fermi; screened; Godfrey–Isgur relativized; relativized screened |
| `--running FORM` | `const` | A, B: `const`, `gi`, `frozen`, `apt`; C, D: `const`, `gi`, `free` |
| `--c on\|off` | `off` | additive constant free, or fixed to 0 |
| `--spin none\|first\|smeared` | `first` | spin terms of A and B |
| `--mu-s GeV\|fit` | `0.1` | screening mass of B and D; `fit` is the same as `--fit-mu-s` |
| `--kinetic nr\|rel` | `nr` | A, B: \(p^2/2\mu\) or \(\sqrt{p^2+m^2}-m\) (needs a smeared coupling) |
| `--fix NAME=VALUE` | | remove a parameter from the fit (repeatable) |
| `--free NAME` | | release a parameter the model keeps fixed (repeatable) |
| `--lambda GeV`, `--gluon-mass GeV` | 0.30, 0.50 | shape of the frozen and APT couplings |
| `--one-loop`, `--mu-ref GeV` | off, 1 | one-loop static potential (A, B with constant coupling) |

### Fit

| option | default | meaning |
|---|---|---|
| `--systems LIST` | `ccbar,bbar,bc` | which systems; `bc` is a prediction |
| `--floor MeV` | iterate | hold the model error fixed |
| `--floor-weights SYS:LABEL=W,...` | 1 | state-dependent model error \(W_i\sigma\) |
| `--fit-widths` | off | include the measured widths in the fit |
| `--shared NAMES` | | joint \(c\bar c + b\bar b\) fit with common parameters, e.g. `b` or `b,alpha_s` |
| `--fitter lm\|minuit2` | `minuit2` with ROOT, else `lm` | minimiser |
| `--minuit-check` | off | Migrad, Hesse and Minos at the best fit (ROOT) |
| `--multistart K` | 0 | `K` extra random starts |
| `--start SYS:N=V,...` | | one more starting point |

### Uncertainty and validation

| option | meaning |
|---|---|
| `--loo` | exact leave-one-out refits and jackknife errors |
| `--lmo` | leave out whole multiplets |
| `--kfold K` | repeated `K`-fold cross-validation (10 random splits) |
| `--learning-curve` | training and test error against the number of states |
| `--bootstrap B` | `B` parametric bootstrap replicas |
| `--mcmc STEPS` | Metropolis sampling, 4 chains |
| `--wf-band` | 68 % band of every wave function |
| `--wavefunctions` | print the expansion coefficients |
| `--nested-check MeV` | smallest basis that converges every state to this accuracy |

### Numerics and files

| option | default | meaning |
|---|---|---|
| `--basis n,r1,rmax` | `37,0.05,15` | Gaussians and their shortest and longest range (GeV⁻¹) |
| `--complex nc,rho1,rhomax,omega` | off | add complex-range Gaussians (A, B) |
| `--optimize-basis` | off | variational `r1`, `rmax` per system |
| `--eta X` | 1e-12 | overlap eigenvalue cut |
| `--gi-nq N` | 64 | quadrature nodes of the momentum integrals (C, D) |
| `--gi-sandwich closure\|exact` | `closure` | how C and D evaluate \(f(p)\,W(r)\,f(p)\) |
| `--threads T`, `--seed S` | 1, 20261011 | |
| `--pdg FILE`, `--root DIR` | `data/…`, repository | PDG file; directory with `config/` (repository or installation; `QS_ROOT`) |
| `--out FILE`, `--log FILE` | | JSON record; copy of the printed text |

## qs few

```text
qs few --potential al1|al2|ap1|ap2 --particles LIST --S S [options]
qs few --model A|B --theta f:m,alpha_s,b,c,sigma,mu_s ... --particles LIST --S S [options]
```

Prints one JSON object.

| option | default | meaning |
|---|---|---|
| `--particles f1,f2,...` | | `u d s c b`; supported orders: \(q\bar q\), \(qqq\), \(qq\bar q\bar q\), \(q\bar qq\bar q\), \(qqqq\bar q\) |
| `--anti 0,0,1,1` | all quarks | which particles are antiquarks |
| `--S` | 0 | total spin |
| `--potential` | `fitted` | `fitted` (models A, B with `--theta`) or a published potential |
| `--model`, `--running`, `--spin`, `--lambda`, `--gluon-mass` | as in `qs fit` | the fitted model |
| `--theta f:...` | | fitted parameters of the \(f\bar f\) system (once per flavour) |
| `--rule k` | 0 | interpolation rule 0–3 for unequal flavours |
| `--isospin0 i,j` | | particles `i`, `j` (light) in an isospin singlet |
| `--basis n,r1,rmax` | `10,0.05,8` | ranges of every Jacobi coordinate |
| `--rmax-cluster R` | `rmax` | longest range of the coordinate between clusters |
| `--random N`, `--seed S` | 0, 20261202 | extra fully correlated Gaussians |
| `--mass-scale mu` | off | scale ranges with the reduced mass of each coordinate |
| `--select N` | 0 | add `N` Gaussians by [stochastic selection](../physics/few-body.md#selecting-the-basis) for the lowest level |
| `--select-pool M`, `--select-take K` | 150, 5 | candidates drawn and kept per round |
| `--select-range r1,rmax` | `0.1,6` | range window of the fresh candidates (GeV⁻¹, scaled like `--random` with `--mass-scale`); neighbours of earlier winners may leave it |
| `--select-seed S` | 20261204 | seed of the candidates |
| `--csm theta` | 0 | complex-scaling angle (rad) |
| `--csm-window lo,hi` | all | energy window of the complex eigenvalues (GeV) |
| `--levels L` | 4 | number of levels |

## qs study

Small evaluations at fixed parameters, each reproducing numbers quoted in the notes.

| command | prints | options |
|---|---|---|
| `qs study gi-levels` | Godfrey–Isgur levels at the published parameters | `--sandwich closure\|exact`, `--n`, `--r1`, `--rmax`, `--levels`, `--exact-rmax` |
| `qs study complex-levels` | excited levels on real and complex-range bases | `--levels` |
| `qs study contact-r0` | \(\lvert R(0)\rvert^2\) with the contact term outside or inside \(H\) | `--m`, `--alpha`, `--b`, `--c`, `--sigma` |

## qs run

```text
qs run request.json
qs run -            # read from standard input
```

Prints the answer object and exits with 0 on success, 1 if the engine refused the request. See the
[request interface](../API.md).

## qs sweep

```text
qs sweep <name|all> [--results DIR] [--jobs N] [--only REGEX] [--pdg FILE] [--list]
qs sweep stop [--results DIR]
```

`--results` defaults to `results`, `--jobs` to the number of cores minus 2. The names are listed in
[the full analysis](../tutorials/full-analysis.md#the-sweeps).

## qs selection

```text
qs selection RESULTS [--rule pm|apriori|apriori_half|apriori_double] [--pdg FILE] [--csv FILE]
```

## qs report

```text
qs report RESULTS [--out DIR] [--pdg FILE]
```

Writes to `docs/report` by default. Figures and `RESULTS/qgem_sweep.root` need a build with ROOT.

## qs multiquark, qs al1

```text
qs multiquark [--results DIR] [--out DIR] [--jobs N] [--only REGEX]
qs al1        [--results DIR] [--out DIR] [--jobs N]
```
