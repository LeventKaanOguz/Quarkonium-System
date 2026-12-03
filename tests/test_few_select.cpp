// Stochastic variational selection: it only ever adds variational freedom, it
// is reproducible, and the basis it returns, solved from scratch, gives the
// level it reports and reaches what a much larger fixed basis gives.
#include <gtest/gtest.h>

#include <stdexcept>

#include "few/quark_model.hpp"
#include "few/select.hpp"
#include "few/standard.hpp"
#include "few/system.hpp"

using namespace qgem::few;

namespace {

/// a small basis for the ccc baryon (S = 3/2) in AL1
FewBodyProblem ccc(int n, int random) {
  StandardSpec s;
  s.flavour = {'c', 'c', 'c'};
  const auto al1 = semay_params("AL1");
  for (char f : s.flavour) s.m.push_back(semay_mass(al1, f));
  s.S = 1.5;
  s.n = n, s.r1 = 0.1, s.rmax = 8.0, s.random = random;
  return standard_problem(s, semay_pairs(al1, s.flavour));
}

SelectionSpec small_selection() {
  SelectionSpec s;
  s.n_add = 24, s.pool = 40, s.take = 4;
  s.r1 = 0.2, s.rmax = 8.0;
  return s;
}

}  // namespace

TEST(FewSelect, LevelFallsAndTheBasisSolvedFromScratchGivesIt) {
  FewBodyProblem p = ccc(2, 0);
  const double before = solve(p, 1).levels[0].E;
  const Selection sel = select_functions(p, small_selection());
  ASSERT_EQ(sel.functions.size(), 24u);
  ASSERT_EQ(sel.history.size(), 7u);  // the start and six rounds
  EXPECT_NEAR(sel.history.front().E, before, 1e-8);
  for (std::size_t i = 1; i < sel.history.size(); ++i)
    EXPECT_LE(sel.history[i].E, sel.history[i - 1].E + 1e-10) << i;
  p.extra = sel.functions;
  const double after = solve(p, 1).levels[0].E;
  EXPECT_NEAR(after, sel.history.back().E, 1e-6);
  // a much larger fixed basis as the reference: the selected one, with a
  // fraction of its functions, comes within a few MeV of it
  const double reference = solve(ccc(8, 100), 1).levels[0].E;
  EXPECT_GT(before - reference, 0.050);
  EXPECT_LT(after - reference, 0.005);
  EXPECT_GT(after - reference, -0.001);
}

TEST(FewSelect, IsReproducibleAndDependsOnTheSeed) {
  const FewBodyProblem p = ccc(2, 0);
  SelectionSpec s = small_selection();
  s.n_add = 8;
  const Selection a = select_functions(p, s), b = select_functions(p, s);
  ASSERT_EQ(a.functions.size(), b.functions.size());
  for (std::size_t i = 0; i < a.functions.size(); ++i)
    EXPECT_EQ((a.functions[i] - b.functions[i]).norm(), 0.0) << i;
  s.seed += 1;
  const Selection c = select_functions(p, s);
  EXPECT_GT((a.functions[0] - c.functions[0]).norm(), 0.0);
}

TEST(FewSelect, IdenticalAntiquarksAndAFinalShortRound) {
  // T_bb in AL1: the antisymmetriser annihilates part of every candidate's
  // spin-colour block, and 7 functions leave a last round of 3
  StandardSpec s;
  s.flavour = {'b', 'b', 'u', 'd'};
  const auto al1 = semay_params("AL1");
  for (char f : s.flavour) s.m.push_back(semay_mass(al1, f));
  s.S = 1, s.isospin0 = {{2, 3}};
  s.n = 2, s.r1 = 0.2, s.rmax = 6.0, s.mass_scale = 1;
  FewBodyProblem p = standard_problem(s, semay_pairs(al1, s.flavour));
  SelectionSpec spec;
  spec.n_add = 7, spec.pool = 30, spec.take = 4;
  const Selection sel = select_functions(p, spec);
  ASSERT_EQ(sel.functions.size(), 7u);
  ASSERT_EQ(sel.history.size(), 3u);
  EXPECT_LT(sel.history.back().E, sel.history.front().E);
  p.extra = sel.functions;
  const FewBodyResult r = solve(p, 1);
  EXPECT_NEAR(r.levels[0].E, sel.history.back().E, 1e-6);
  EXPECT_LT(sel.history.back().n_kept, 6 * r.n_spatial);
}

TEST(FewSelect, RejectsABadSpecification) {
  const FewBodyProblem p = ccc(2, 0);
  SelectionSpec s = small_selection();
  s.r1 = 0;
  EXPECT_THROW(select_functions(p, s), std::invalid_argument);
  s = small_selection(), s.pool = 0;
  EXPECT_THROW(select_functions(p, s), std::invalid_argument);
  s = small_selection(), s.n_add = 100000;
  EXPECT_THROW(select_functions(p, s), std::invalid_argument);
  s = small_selection(), s.n_add = 0;
  EXPECT_TRUE(select_functions(p, s).functions.empty());
}
