#pragma once
// Stochastic variational selection of correlated Gaussians (Kukulin and
// Krasnopol'sky; Varga and Suzuki): starting from the functions of a problem,
// candidates are drawn at random, each is scored by how far it would lower the
// lowest level, and the best are kept. The result is an ordinary list of extra
// Gaussians: the energy of the enlarged problem, solved from scratch by
// solve(), is a variational upper bound like any other.
#include <vector>

#include "core/types.hpp"
#include "few/system.hpp"

namespace qgem::few {

struct SelectionSpec {
  int n_add = 0;   ///< spatial functions to add
  int pool = 150;  ///< candidates drawn per round
  int take = 5;    ///< candidates kept per round, at most
  /// range window of the candidates (the length unit of the problem), scaled
  /// per pair or coordinate with FewBodyProblem::mass_scale_ref like the
  /// random set. It bounds the fresh draws only: the neighbours of the last
  /// round's winners (a quarter of the pool) multiply every range by a
  /// log-normal factor and may leave it, so that near a threshold the selected
  /// ranges can grow well beyond rmax.
  double r1 = 0.1, rmax = 6.0;
  unsigned long seed = 20261204;
  /// a direction of a candidate whose squared norm outside the span of the
  /// basis is below this is ignored (conditioning)
  double cut = 1e-7;
  /// two candidates of one round that overlap more than this are not both kept
  double max_overlap = 0.9;
};

struct SelectionRound {
  int n_spatial = 0;  ///< spatial functions in the basis
  int n_kept = 0;     ///< independent spin-colour-space directions
  double E = 0;       ///< lowest level, offset included
};

struct Selection {
  /// the added Gaussians exp(-xi^T A xi / 2) in the reference coordinates: to
  /// be appended to FewBodyProblem::extra
  std::vector<Mat> functions;
  /// the basis before the first round and after every round
  std::vector<SelectionRound> history;
};

/// Select `s.n_add` functions for the lowest level of `p` (its channels,
/// random set and extra functions form the starting basis). Complex scaling is
/// ignored. Deterministic for a given seed. Stops early if no candidate of a
/// round has a direction outside the basis. Throws std::invalid_argument on a
/// bad specification or if the final dimension would exceed p.max_dim.
Selection select_functions(const FewBodyProblem& p, const SelectionSpec& s);

}  // namespace qgem::few
