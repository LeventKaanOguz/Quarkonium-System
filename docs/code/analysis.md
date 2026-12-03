# 5. Analysis pipeline

## The run

`report/run.cpp` is the end-to-end fit: load data, build the model and parameters, fit each system with its floor,
compute predictions, errors, widths and diagnostics, print them and write the
[record](../reference/files.md#run-record). Details worth copying:

- An extended model is also started from the minimum of the simpler model nested in it, so adding a parameter can
  never make \(\chi^2\) worse through a bad start.
- The \(B_c\) has no data to fit. Its parameters are interpolated in the pair's reduced mass between the
  \(c\bar c\) and \(b\bar b\) fits; four interpolation rules are implemented and their spread is quoted as a
  systematic.

## Sweeps

A sweep is a list of jobs, each a set of `qs fit` options. The runner starts them as **separate processes** of a
frozen copy of the binary, so one failing fit cannot take down the rest and rebuilding during a run cannot mix
versions. A job is finished when its JSON exists, which makes every sweep resumable with no state file:

```cpp
--8<-- "src/analysis/sweeps.cpp:run_one"
```

Later sweeps read earlier records for starting points. `qs sweep stop` kills the process group.

## Records, selection, report

`records` reads the JSON files and defines the configurations and the physical set. `selection` applies the
[rule](../physics/selection.md) to them: pure functions from records to verdicts, so it can be tested on stored
inputs. `report`, `tables` and `validity` write CSV and Markdown; `root/figures` draws, if ROOT is there.

## Porting from Python

These modules replaced Python scripts. The method was parity: run both on the same records and compare outputs,
byte for byte where possible. The remaining differences (eigenvector sign convention, number formatting, round-off)
are listed in the [development log](../P0c.md). The statistics that had come from SciPy (Shapiro–Wilk, incomplete
beta, quantiles) were written out and tested against reference values.
