#pragma once
// The sweeps: which fits are run over the model configurations, with which
// command line, and a resumable parallel runner. A run whose JSON exists is
// skipped, so an interrupted sweep resumes where it stopped.
//
//   lm      Levenberg-Marquardt, 9 starts
//   minuit  Minuit2 Migrad from the default start, Hesse and Minos
//   main    the final fits: seeded with the minima of lm and minuit for the
//           configuration and the models nested in it; exact leave-one-out
//           with the floor re-solved in every refit
//   floor0  the conventional fit, PDG errors only (sigma_th = 0), physical set
//   floor   common fixed floor (10 MeV): sensitivity of the same
//   floor2  per-system declared mass error (Paule-Mandel pooled over the
//           physical set): chi2/nu and p graded, AIC, AICc, BIC, evidence
//   joint   c cbar + b bbar with one string tension b: universality, B_c
//   joint2  the same with the flavour-independent coupling or smearing shared
//   widths  masses and the measured annihilation widths fitted together
//   cv      leave-multiplet-out, repeated 4-fold, learning curves
//   stats   bootstrap, Bayesian posterior (floor marginalised) with posterior
//           predictive checks, jackknife (the physical set and two contrasts)
//   nested  basis convergence of every state on nested sizes 10 ... 145
//   bopt    each model's own variational (r1, rmax)
//   bgrid   the (r1, rmax) plane: level sum and fit
//   shape   state-dependent floors (shapes from the reference model)
//   rel     semi-relativistic kinetic energy for A/B (running couplings)
//   rep     the four representative models with the B_c systematic
//   oneloop A and B, constant coupling: tree level and one loop at mu_ref
//   cx      A/B with a mixed real + complex-range basis
//   screen  screening mass fitted, shared, and profiled over fixed values
//   studies qgem_study runs (GI levels, contact term, complex ranges)
//   apriori, apriori_half, apriori_double
//           the physical set refitted at the a-priori declared error and at
//           half and twice it
//
// lm and minuit come first, main reads them, and the rest read main.
#include <map>
#include <memory>
#include <string>
#include <vector>

#include "analysis/records.hpp"

namespace qgem::analysis {

/// The configurations nested in `tag` (one parameter or group fewer).
std::vector<std::string> nested_nulls(const std::string& tag);

/// The sweeps, in the order of "all".
const std::vector<std::string>& sweep_names();

struct Job {
  std::string tag;
  std::vector<std::string> args;  ///< of the qgem command line
};

/// The jobs of one sweep, built from the records already in `results`
/// (seeds, physical set, declared errors); `only`: a regular expression the
/// tag must contain. The slow (relativized) fits come first.
std::vector<Job> sweep_jobs(const std::string& results,
                            const std::string& sweep,
                            const std::string& only = "");

struct RunOptions {
  std::string results = "results";
  std::string qgem;        ///< the fit binary
  std::string qgem_study;  ///< the study binary
  std::string pdg;         ///< passed as --pdg if not empty
  std::string only;
  int jobs = 1;  ///< fits run at the same time
  /// Put this process into its own process group and record it in
  /// <results>/sweep-<name>.pid, so that stop_sweeps ends it and its fits. For
  /// a program that does nothing else (qs sweep).
  bool stoppable = false;
};
/// Runs a sweep ("all": every sweep in order), writing
/// <results>/<sweep>/<tag>.json, .txt and .log. Returns the number of failed
/// runs. Progress is printed to standard output.
int run_sweeps(const std::string& sweep, const RunOptions& opt);
/// Stops every running sweep over `results` (and its fits).
int stop_sweeps(const std::string& results);

}  // namespace qgem::analysis
