#pragma once
// The model-selection rule. A model wins only if it
//   Gate 1: reproduces the observables - no rejection at alpha = 0.05 after
//     Holm's correction over its four Pearson tests (masses at the declared
//     error and the decay benchmark, c cbar and b bbar), with the decays both
//     in the registered linear form and in the log form;
//   Gate 2: is physically sound - non-degenerate fit (condition < 1e10), basis
//     converged at n <= 37, radial nodes = radial quantum number, m_b - m_c in
//     the heavy-quark window and sqrt(b) = 0.44 +- 0.04 GeV within 2 sigma, the
//     1P centre of gravity minus h at the PDG value within 2 sigma, <v^2> <
//     0.5;
// and among those has the lowest AIC = chi2_masses + chi2_decays + 2 p. The
// best compromise is the model whose worst failed check is the mildest. The
// history of the rule: docs/EXPLANATION.md of v1.4.0, "Model selection".
#include <array>
#include <optional>
#include <string>
#include <utility>
#include <vector>

#include "analysis/records.hpp"
#include "data/pdg.hpp"

namespace qgem::analysis {

/// sqrt(b) of the lattice, 0.44 GeV +- 10 % (scale setting).
inline constexpr std::array<double, 2> kSqrtSigma{0.40, 0.48};  // GeV
/// The largest <v^2> of a fitted state that a potential model may have.
inline constexpr double kV2Max = 0.5;

enum class DecayTest { Linear, Log };

/// m_b - m_c from heavy-quark symmetry: spin-averaged B and D masses plus the
/// kinetic correction for lambda_1 in [-0.5, 0] GeV^2 (GeV).
std::pair<double, double> quark_mass_window(const PdgDatabase& pdg);

struct DecayLog {
  double chi2 = 0;
  int n = 0;
  std::string worst;  ///< label of the largest pull
  double worst_z = 0;
};
/// The decay benchmark of a system in r = ln(Gamma_PDG / Gamma_NLO).
std::optional<DecayLog> decay_log_chi2(const api::Value& system);

struct SelectionInput {
  const Records& main;    ///< the final fits (physics checks)
  const Records& graded;  ///< fits at the declared mass error, merged
  const Records& nested;  ///< basis-convergence runs
  std::vector<std::string> tags;
  std::array<double, 2> floors_mev;  ///< declared mass error, ccbar and bbar
  std::pair<double, double> window;  ///< quark_mass_window
};

struct Selection {
  /// One object per model, ordered by (failed checks, AIC); "fails" is an
  /// array, "sev" maps each failed check to its severity.
  std::vector<api::Value> rows;
  std::optional<std::string> winner;
  std::optional<std::string> best_compromise;
};

Selection select(const SelectionInput& in, DecayTest decays);
/// Gate 1 in both decay forms: a model passes only if it passes both.
Selection select_both(const SelectionInput& in);

}  // namespace qgem::analysis
