# Baryons and tetraquarks

`qs few` (or the `system` task) solves two to five quarks in total orbital angular momentum \(L = 0\) with
[correlated Gaussians](../physics/few-body.md).

## A triply heavy baryon

In the published AL1 potential:

```bash
./build/release/qs few --potential al1 --particles c,c,c --S 1.5 --basis 8,0.1,8
```

The ground state of \(\Omega_{ccc}\) comes out at 4.799 GeV in 0.2 s (192 spatial functions, of which 64 survive the
antisymmetrisation).

With parameters taken from a meson fit instead (model A, APT coupling, smeared spin terms; no parameter is adjusted
to the baryon):

```bash
./build/release/qs few --model A --running apt --spin smeared \
    --theta c:1.66806,1.96572,0.116956,0,1.53957,0.1 --particles c,c,c --S 1.5
```

giving 4.819 GeV. These parameters are the charmonium minimum found by
`qs fit --systems ccbar --running apt --spin smeared --multistart 6` (see [your first fit](first-fit.md#7-variations-to-try)).
The numbers after `c:` are \(m, \alpha_s, b, c, \sigma, \mu_s\).

## A doubly bottom tetraquark

\(T_{bb} = bb\bar u\bar d\) with isospin 0 and \(J^P = 1^+\):

```bash
./build/release/qs few --potential al1 --particles b,b,u,d --anti 0,0,1,1 --S 1 --isospin0 2,3 \
    --basis 4,0.1,12 --rmax-cluster 12 --random 50 --mass-scale 1 --levels 2
```

| level | mass (GeV) | weight of \(\bar 3_{bb}3\) | \(r_{bb}\) (fm) | \(r_{\bar u\bar d}\) (fm) |
|---|---|---|---|---|
| ground | 10.5279 | 0.978 | 0.33 | 0.81 |
| first excited | 10.6678 | 0.315 | 1.46 | 1.70 |

Is the ground state bound? Compare with the lightest pair of mesons it could fall apart into, \(\bar B\bar B^*\),
**computed with the same potential**:

```bash
for S in 0 1; do
  echo '{"task":"system","model":{"family":"AL1"},"particles":["b","u~"],"S":'$S',"levels":1,
         "basis":{"n":20,"r1":0.05,"rmax":15}}' | ./build/release/qs run -
done
```

gives 5.2935 and 5.3505 GeV, so the threshold is 10.6440 GeV and this small basis already binds \(T_{bb}\) by
116 MeV. The variational principle makes that a safe statement: the true energy of the four-body ground state is at
most 10.5279 GeV. With the large basis of the [AL1 report](../report/al1.md) the binding reaches 140 MeV.

The compact heavy pair (\(r_{bb} = 0.33\) fm) in colour \(\bar 3\) shows the mechanism: two heavy quarks form a
small, strongly bound "heavy antiquark" which the two light antiquarks then dress, as in a heavy baryon.

## Letting the basis choose itself

Instead of a larger grid, start small and [select](../physics/few-body.md#selecting-the-basis) Gaussians for the
ground state:

```bash
./build/release/qs few --potential al1 --particles b,b,u,d --anti 0,0,1,1 --S 1 --isospin0 2,3 \
    --basis 3,0.1,4 --rmax-cluster 6 --random 50 --mass-scale 1 --select 250 --levels 2
```

The ground state falls to 10.4907 GeV, 153 MeV below the threshold, with 381 spatial functions: 13 MeV deeper
than the 1248-function grid of the report, in a couple of minutes on one core. The `selection` list in the output
records the level after every round, which shows how fast it settles. The same command with `c,c,u,d` gives
3.8631 GeV for \(T_{cc}\), 15 MeV below \(DD^*\). Repeat with another `--select-seed` to see the remaining
spread.

## Reading the options

| option | role |
|---|---|
| `--particles`, `--anti` | flavours and which of them are antiquarks |
| `--S` | total spin |
| `--isospin0 i,j` | light particles `i`, `j` form an isospin singlet |
| `--basis n,r1,rmax` | ranges per Jacobi coordinate of the rearrangement channels |
| `--rmax-cluster` | longest range of the coordinate between the two clusters |
| `--random N` | `N` additional fully correlated Gaussians (fixed seed, `--seed`) |
| `--mass-scale mu` | scale ranges with the reduced mass of each pair |
| `--select N` | `N` Gaussians chosen for the lowest level |
| `--csm theta` | complex scaling, to look for resonances |

## Resonance or continuum?

An energy above a threshold in a finite basis is not yet a state: most such levels are discretised two-meson
scattering states, which keep moving as the basis stretches. Two tools separate them: the *stabilisation* test
(stretch the meson–meson coordinate and see what stays put) and [complex scaling](../physics/few-body.md#resonances).

## Pentaquarks

```bash
./build/release/qs few --potential al1 --particles c,c,c,c,c --anti 0,0,0,0,1 --S 1.5 \
    --basis 2,0.1,6 --random 10
```

gives a lowest level of 8.865 GeV in seconds. Raising the basis to `--basis 3,0.1,6 --random 30` (1089 functions after
the antisymmetrisation, about five minutes on two cores) lowers it to 8.786 GeV. A drop of 80 MeV from a modest
enlargement says plainly that neither number is converged. The matrices are dense, so growth is steep; the engine is
validated for five bodies against exact answers, but no convergence study of a pentaquark has been done. Treat the
numbers as upper bounds, not as a spectrum.
