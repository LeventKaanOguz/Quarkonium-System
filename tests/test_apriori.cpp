// The declared (a-priori) mass error: the truncation residuals pooled over the
// A and B models through the Paule-Mandel equation.
#include <gtest/gtest.h>

#include <cmath>
#include <random>
#include <string>
#include <vector>

#include "analysis/records.hpp"
#include "api/value.hpp"

using namespace qgem::analysis;
using qgem::api::Value;

namespace {
// a sweep of `models` A records with `n` fitted states per system
struct Synthetic {
  int models, n, nu;
  double sigma_exp;
  std::vector<double> residuals;  // of every state, in the order drawn
  Records records(double mass_shift = 0.0) const {
    Records out;
    std::size_t next = 0;
    for (int m = 0; m < models; ++m) {
      Value systems = Value::array();
      for (const char* name : kSystems) {
        Value states = Value::array(), V = Value::array();
        for (int i = 0; i < n; ++i) {
          Value s = Value::object();
          s.set("label", "s" + std::to_string(i))
              .set("in_fit", 1)
              .set("pdg_GeV", 3.0 + 0.1 * i + mass_shift)
              .set("model_GeV", 3.0 + 0.1 * i + mass_shift + 0.001 * m)
              .set("trunc_GeV", residuals.at(next++))
              .set("floor_w", 1.0);
          states.push(std::move(s));
          std::vector<double> row(n, 0.0);
          row[i] = sigma_exp * sigma_exp;
          V.push(Value::list(row));
        }
        Value s = Value::object();
        s.set("system", name)
            .set("nu", nu)
            .set("states", std::move(states))
            .set("V_exp_GeV2", std::move(V));
        systems.push(std::move(s));
      }
      Value run = Value::object();
      run.set("systems", std::move(systems));
      out.emplace("A-m" + std::to_string(1000 + m), std::move(run));
    }
    return out;
  }
  std::vector<std::string> tags() const {
    std::vector<std::string> t;
    for (const auto& [tag, r] : records()) t.push_back(tag);
    return t;
  }
};

Synthetic draw(int models, int n, int nu, double sigma, double sigma_exp,
               unsigned seed) {
  std::mt19937 rng(seed);
  std::normal_distribution<double> normal;
  Synthetic s{models, n, nu, sigma_exp, {}};
  for (int i = 0; i < 2 * models * n; ++i)
    s.residuals.push_back(normal(rng) * std::hypot(sigma, sigma_exp));
  return s;
}
}  // namespace

TEST(Apriori, ResidualsOfAKnownScatterGiveItBack) {
  const double sigma = 0.012;
  const Synthetic s = draw(400, 8, 8, sigma, 5e-4, 20261202);
  const auto floors = apriori_floors(s.records(), s.tags());
  for (const Floor& f : floors) {
    EXPECT_NEAR(f.value / (1e3 * sigma), 1.0, 0.04);
    EXPECT_LT(f.lo, f.value);
    EXPECT_GT(f.hi, f.value);
  }
}

TEST(Apriori, WithoutExperimentalErrorsItIsTheRegressionEstimate) {
  const Synthetic s = draw(12, 6, 4, 0.01, 1e-9, 7);
  const auto floors = apriori_floors(s.records(), s.tags());
  std::size_t next = 0;
  double sum[2] = {0, 0};
  for (int m = 0; m < s.models; ++m)
    for (int k = 0; k < 2; ++k)
      for (int i = 0; i < s.n; ++i) {
        const double r = s.residuals[next++];
        sum[k] += r * r;
      }
  for (int k = 0; k < 2; ++k)
    EXPECT_NEAR(floors[k].value, 1e3 * std::sqrt(sum[k] / (s.models * s.nu)),
                1e-6);
}

TEST(Apriori, TheMassResidualsDoNotEnter) {
  const Synthetic s = draw(12, 8, 4, 0.01, 3e-4, 3);
  const auto a = apriori_floors(s.records(0.0), s.tags());
  const auto b = apriori_floors(s.records(0.25), s.tags());
  for (int k = 0; k < 2; ++k) {
    EXPECT_GT(a[k].value, 0);
    EXPECT_DOUBLE_EQ(a[k].value, b[k].value);
  }
}
