#pragma once
// The report of a sweep: the tables behind every number (CSV), their text
// (Markdown) and what the figures are drawn from.
#include <string>
#include <utility>
#include <vector>

#include "analysis/records.hpp"
#include "analysis/tables.hpp"
#include "analysis/validity.hpp"

namespace qgem::analysis {

/// The records of the sweeps; a sweep that has not been run is empty.
struct Sweeps {
  Records main, lm, minuit, floor, floor0, floor2, cv, stats, nested, bopt,
      bgrid, joint, joint2, widths, shape, rel, apriori, apriori_half,
      apriori_double;
};
Sweeps load_sweeps(const std::string& results);

/// lattice QCD, n_f = 2: r_c = 2.5 r_0 with r_0 = 0.5 fm (Bali et al., SESAM,
/// Phys. Rev. D 71, 114513 (2005), hep-lat/0505012)
inline constexpr double kStringBreakingFm = 1.25;

struct Report {
  /// (name of the CSV file without ".csv", rows), in the order of writing.
  std::vector<std::pair<std::string, Rows>> tables;
  std::string markdown;
  std::string apriori_markdown;  ///< empty without the a-priori sweeps
  std::string selected;  ///< the winner of the rule, or the best compromise
  bool has_winner = false;
  Tags physical;  ///< ordered by the combined theory floor
  std::vector<std::string> weight_names;   ///< criteria of model_weights
  std::vector<std::string> average_names;  ///< weight sets of the averages
  Agreement agreement;
  Rows states;  ///< every state of every model (analysis/states.hpp)
  std::string states_markdown;  ///< those of the selected model

  /// The rows of a table; empty if the report has none of that name.
  const Rows& table(const std::string& name) const;
  void add(const std::string& name, Rows rows);
};

/// `pdg`: the PDG database (the heavy-light mesons and eta_c, J/psi).
Report build_report(const Sweeps& sweeps, const std::string& pdg);

/// The tables at the a-priori (truncation) error and at half and twice it;
/// throws if a fit of the physical set is missing.
void add_apriori(const Sweeps& sweeps, const std::string& pdg, Report& report);

/// <out>/data/*.csv, <out>/tables.md, <out>/states.md and <out>/apriori.md.
void write_report(const Report& report, const std::string& out);

/// ln P(chi^2_nu >= x), also where the probability underflows.
double chi2_log_sf(double x, int nu);

}  // namespace qgem::analysis
