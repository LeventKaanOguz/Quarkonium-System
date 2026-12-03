#pragma once
// The standard N = 2..5 problem of a set of quarks: identical particles from
// flavour and particle type, every rearrangement channel, the random
// correlated set. One construction for the command line, the API and the
// bindings.
#include <string>
#include <utility>
#include <vector>

#include "few/system.hpp"

namespace qgem::few {

struct StandardSpec {
  std::vector<char> flavour;  ///< u, d, s, c, b
  std::vector<bool> anti;     ///< empty: q q~, q q q, q q q~ q~, q q q q q~
  std::vector<double> m;      ///< one mass per particle, GeV
  double S = 0;
  /// pairs of u/d quarks (or antiquarks) in an isospin-0 state
  std::vector<std::pair<int, int>> isospin0;
  int n = 10;
  double r1 = 0.05, rmax = 8.0;
  double rmax_cluster = -1;  ///< <= 0: rmax
  int random = 0;
  unsigned long seed = 20261202;
  double mass_scale = 0;
  double csm_theta = 0;
};

/// `pairs` are the pair operators of the model for these particles; the offset
/// is the sum of the masses.
FewBodyProblem standard_problem(const StandardSpec& s,
                                std::vector<PairInteraction> pairs);

}  // namespace qgem::few
