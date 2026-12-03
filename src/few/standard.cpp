#include "few/standard.hpp"

#include <stdexcept>

namespace qgem::few {

FewBodyProblem standard_problem(const StandardSpec& s,
                                std::vector<PairInteraction> pairs) {
  const int N = static_cast<int>(s.flavour.size());
  if (N < 2 || N > 5)
    throw std::invalid_argument("standard_problem: 2 to 5 particles");
  if (static_cast<int>(s.m.size()) != N)
    throw std::invalid_argument("standard_problem: one mass per particle");
  std::vector<bool> anti = s.anti;
  if (anti.empty()) {
    anti.assign(N, false);
    if (N == 2) anti = {false, true};
    if (N == 4) anti = {false, false, true, true};
    if (N == 5) anti = {false, false, false, false, true};
  }
  if (static_cast<int>(anti.size()) != N)
    throw std::invalid_argument("standard_problem: one anti flag per particle");

  FewBodyProblem p;
  p.m = s.m;
  p.anti = anti;
  p.S = s.S;
  p.pairs = std::move(pairs);
  for (double m : p.m) p.offset += m;
  // isospin-0 pairs: a symmetric group (u and d count as one flavour there)
  std::vector<bool> used(N, false);
  for (auto [i, j] : s.isospin0) {
    if (i < 0 || j < 0 || i >= N || j >= N || i == j || used[i] || used[j] ||
        anti[i] != anti[j] ||
        std::string("ud").find(s.flavour[i]) == std::string::npos ||
        std::string("ud").find(s.flavour[j]) == std::string::npos ||
        p.m[i] != p.m[j])
      throw std::invalid_argument(
          "isospin0: two u/d quarks or antiquarks of equal mass");
    p.identical.push_back({i, j});
    p.group_sign.push_back(+1);
    used[i] = used[j] = true;
  }
  // identical particles: same flavour and same quark/antiquark type
  for (int i = 0; i < N; ++i) {
    if (used[i]) continue;
    std::vector<int> g = {i};
    for (int j = i + 1; j < N; ++j)
      if (!used[j] && s.flavour[j] == s.flavour[i] && anti[j] == anti[i])
        g.push_back(j), used[j] = true;
    if (g.size() > 1) {
      p.identical.push_back(g);
      p.group_sign.push_back(-1);
    }
  }
  // channels: every K-type rotation (N = 2, 3), the three H-type pairings (4);
  // for the pentaquark (5) the four baryon + meson splittings, one for each
  // quark that joins the antiquark, and the three pairs of quark pairs
  const double rc = s.rmax_cluster > 0 ? s.rmax_cluster : s.rmax;
  if (N == 2) {
    p.channels = {{{0, 1}, Topology::K, {s.n}, {s.r1}, {s.rmax}}};
  } else if (N == 3) {
    for (auto ord : {std::vector<int>{0, 1, 2}, {1, 2, 0}, {2, 0, 1}})
      p.channels.push_back(
          {ord, Topology::K, {s.n, s.n}, {s.r1, s.r1}, {s.rmax, s.rmax}});
  } else if (N == 4) {
    for (auto ord : {std::vector<int>{0, 1, 2, 3}, {0, 2, 1, 3}, {0, 3, 1, 2}})
      p.channels.push_back({ord,
                            Topology::H,
                            {s.n, s.n, s.n},
                            {s.r1, s.r1, s.r1},
                            {s.rmax, s.rmax, rc}});
  } else {
    for (auto ord : {std::vector<int>{0, 1, 2, 3, 4},
                     {0, 1, 3, 2, 4},
                     {0, 2, 3, 1, 4},
                     {1, 2, 3, 0, 4}})
      p.channels.push_back({ord,
                            Topology::BM,
                            {s.n, s.n, s.n, s.n},
                            {s.r1, s.r1, s.r1, s.r1},
                            {s.rmax, s.rmax, s.rmax, rc}});
    for (auto ord :
         {std::vector<int>{0, 1, 2, 3, 4}, {0, 2, 1, 3, 4}, {0, 3, 1, 2, 4}})
      p.channels.push_back({ord,
                            Topology::DD,
                            {s.n, s.n, s.n, s.n},
                            {s.r1, s.r1, s.r1, s.r1},
                            {s.rmax, s.rmax, s.rmax, rc}});
  }
  p.random = {s.random, s.r1, rc, s.seed};
  p.mass_scale_ref = s.mass_scale;
  p.csm_theta = s.csm_theta;
  p.eta = 1e-11;
  return p;
}

}  // namespace qgem::few
