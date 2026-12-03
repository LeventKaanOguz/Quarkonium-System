// The potentials of Semay and Silvestre-Brac against published meson masses and
// the two independent solvers (GEM two-body, correlated-Gaussian N-body)
// against each other.
#include <gtest/gtest.h>

#include <map>

#include "few/quark_model.hpp"
#include "few/standard.hpp"
#include "models/cache.hpp"
#include "models/pair_model.hpp"
#include "solve/spectrum.hpp"

using namespace qgem;
using namespace qgem::few;

namespace {

double meson(const std::string& set, char q, char qbar, int L, int S, int n) {
  const SemayParams& s = semay_params(set);
  const PairModel m(set, semay_mass(s, q), semay_mass(s, qbar),
                    semay_radial(s, q, qbar));
  MatrixCache cache(BasisSpec{.n = 40, .r1 = 0.02, .rmax = 40.0});
  for (const Channel& ch : m.channels(L, q == qbar))
    if (ch.comps[0].L == L && ch.comps[0].S == S)
      return solve_channel(m, ch, Vec(0), cache).level(n).M;
  throw std::logic_error("no channel");
}

double nbody(const std::string& set, char q, char qbar, int S, int n,
             double theta = 0) {
  const SemayParams& s = semay_params(set);
  StandardSpec sp{.flavour = {q, qbar},
                  .anti = {},
                  .m = {semay_mass(s, q), semay_mass(s, qbar)},
                  .S = static_cast<double>(S),
                  .isospin0 = {},
                  .n = 30,
                  .r1 = 0.03,
                  .rmax = 30.0,
                  .csm_theta = theta};
  const FewBodyResult r =
      solve(standard_problem(sp, semay_pairs(s, {q, qbar})), n + 1);
  if (theta == 0) return r.levels.at(n).E;
  return r.csm_E.at(n).real();
}

struct Row {
  const char* set;
  char q, qbar;
  int S, n;
  double MeV;
};

TEST(Semay, PublishedMesonMasses) {
  // AL1 and AP1: Table 1 of arXiv:2508.11161 and Table II of arXiv:2406.17824
  // (both rounded to 1 MeV)
  const Row rows[] = {
      {"AL1", 's', 'u', 0, 0, 491},  {"AL1", 's', 'u', 1, 0, 904},
      {"AL1", 'c', 'u', 0, 0, 1862}, {"AL1", 'c', 'u', 1, 0, 2016},
      {"AL1", 'b', 'u', 0, 0, 5293}, {"AL1", 'b', 'u', 1, 0, 5350},
      {"AL1", 'c', 'c', 0, 0, 3006}, {"AL1", 'c', 'c', 1, 1, 3641},
      {"AL1", 'b', 'b', 0, 0, 9424}, {"AL1", 'b', 'b', 1, 0, 9462},
      {"AP1", 's', 'u', 0, 0, 498},  {"AP1", 's', 'u', 1, 0, 908},
      {"AP1", 'c', 'u', 0, 0, 1881}, {"AP1", 'c', 'u', 1, 0, 2033},
      {"AP1", 'c', 's', 0, 0, 1955}, {"AP1", 'b', 's', 1, 0, 5418},
      {"AP1", 'c', 'c', 0, 0, 2982}, {"AP1", 'c', 'c', 0, 1, 3605},
      {"AP1", 'b', 'b', 0, 0, 9401}, {"AP1", 'b', 'b', 1, 1, 10014},
      {"AP1", 'b', 'c', 0, 0, 6269}, {"AP1", 'b', 'c', 1, 1, 6875},
  };
  for (const Row& r : rows)
    EXPECT_NEAR(1000 * meson(r.set, r.q, r.qbar, 0, r.S, r.n), r.MeV, 1.2)
        << r.set << ' ' << r.q << r.qbar << " S=" << r.S << " n=" << r.n;
}

TEST(Semay, Ap2PionAndRho) {
  // no published AP2 table at hand: the light mesons fix which of the two
  // printed parameter sets is meant (see few/quark_model.hpp)
  EXPECT_NEAR(1000 * meson("AP2", 'u', 'u', 0, 0, 0), 138, 3);
  EXPECT_NEAR(1000 * meson("AP2", 'u', 'u', 0, 1, 0), 770, 3);
}

TEST(Semay, TwoBodyAndNBodySolversAgree) {
  // AL2 and AP2 use the screened-Coulomb and screened-Gaussian terms: the GEM
  // code integrates them with exp_power and quadrature, the N-body code with
  // its closed forms
  for (const char* set : {"AL1", "AL2", "AP1", "AP2"})
    for (int S : {0, 1})
      for (int n : {0, 1})
        EXPECT_NEAR(meson(set, 'c', 'c', 0, S, n), nbody(set, 'c', 'c', S, n),
                    2e-5)
            << set << " S=" << S << " n=" << n;
}

TEST(Semay, ComplexScalingLeavesBoundStatesInPlace) {
  for (const char* set : {"AL2", "AP2"})
    EXPECT_NEAR(nbody(set, 'c', 'c', 1, 0, 0.1), nbody(set, 'c', 'c', 1, 0),
                2e-6)
        << set;
}

TEST(Semay, UnknownNamesAreRefused) {
  EXPECT_THROW(semay_params("AL1N"), std::invalid_argument);
  EXPECT_THROW(semay_mass(semay_params("AL1"), 't'), std::invalid_argument);
}

}  // namespace
