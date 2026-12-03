// The model-selection statistics against hand-computed values (the checks of
// analysis/test_model_selection.py of v1.4) and against scipy.
#include <gtest/gtest.h>

#include <cmath>
#include <limits>
#include <numbers>
#include <vector>

#include "analysis/statistics.hpp"
#include "stats/stats.hpp"

using namespace qgem;
using namespace qgem::analysis;

namespace {
constexpr double kInf = std::numeric_limits<double>::infinity();
constexpr double kNaN = std::numeric_limits<double>::quiet_NaN();
Vec vec(std::initializer_list<double> x) {
  Vec v(x.size());
  int i = 0;
  for (double y : x) v(i++) = y;
  return v;
}
Mat mat2(double a, double b, double c, double d) {
  Mat m(2, 2);
  m << a, b, c, d;
  return m;
}
}  // namespace

TEST(Statistics, InformationCriteria) {
  EXPECT_DOUBLE_EQ(aicc(3.0, 4, 8), 11.0 + 40.0 / 3.0);
  EXPECT_EQ(aicc(1.0, 4, 5), kInf);
  const Vec w = ic_weights(vec({10.0, 12.0, kNaN}));
  EXPECT_NEAR(w(0), 1 / (1 + std::exp(-1.0)), 1e-14);
  EXPECT_NEAR(w(1), std::exp(-1.0) / (1 + std::exp(-1.0)), 1e-14);
  EXPECT_EQ(w(2), 0.0);
}

TEST(Statistics, LaplaceEvidence) {
  const double lnz = laplace_log_evidence(4.0, {"m1"}, vec({2.0}), vec({0.2}),
                                          Mat::Identity(1, 1));
  EXPECT_NEAR(lnz,
              -2.0 + 0.5 * std::log(2 * std::numbers::pi) + std::log(0.1) -
                  std::log(std::log(10.0)),
              1e-12);
  const double c = laplace_log_evidence(0.0, {"c"}, vec({0.3}), vec({0.05}),
                                        Mat::Identity(1, 1), 1.0, 2.0);
  EXPECT_NEAR(
      c, 0.5 * std::log(2 * std::numbers::pi) + std::log(0.05) - std::log(2.0),
      1e-12);
  EXPECT_TRUE(std::isnan(laplace_log_evidence(0.0, {"a", "b"}, vec({1, 1}),
                                              vec({1, 1}), mat2(1, 1, 1, 1))));
  EXPECT_TRUE(std::isnan(laplace_log_evidence(
      0.0, {"c"}, vec({0.0}), vec({0.8}), Mat::Identity(1, 1))));
}

TEST(Statistics, PredictiveScoresAndWeights) {
  const Vec ld = log_predictive_density(vec({0.0, 0.003}), vec({0.004, 0.004}));
  EXPECT_NEAR(ld(0), -0.5 * std::log(2 * std::numbers::pi * 1.6e-5), 1e-12);
  EXPECT_NEAR(ld(1),
              -0.5 * (std::log(2 * std::numbers::pi * 1.6e-5) + 9e-6 / 1.6e-5),
              1e-12);
  EXPECT_NEAR(student_coverage(1.0, kInf), 0.682689492137, 1e-9);
  EXPECT_NEAR(student_coverage(2.0, 3), 0.860674031441, 1e-9);
  EXPECT_NEAR(student_coverage(1.5, 7), 0.8227015130100299, 1e-12);
  EXPECT_NEAR(variance_ratio_test(1.0, 9, 9), 1.0, 1e-12);
  EXPECT_NEAR(variance_ratio_test(30.0, 4, 9), 6.490886263298391e-05, 1e-12);
  const Mat one = mat2(0.9, 0.9, 0.1, 0.1).array().log().matrix();
  EXPECT_NEAR(stacking_weights(one)(0), 1.0, 1e-6);
  const Mat half = mat2(0.9, 0.1, 0.1, 0.9).array().log().matrix();
  EXPECT_NEAR(stacking_weights(half)(0), 0.5, 1e-6);
}

TEST(Statistics, ModelAverageAndMultipleTesting) {
  const Average a = model_average(vec({1, 3}), vec({0, 0}), vec({0.5, 0.5}));
  EXPECT_NEAR(a.mean, 2.0, 1e-14);
  EXPECT_NEAR(a.unconditional, 1.0, 1e-14);
  EXPECT_NEAR(a.spread, 1.0, 1e-14);
  EXPECT_NEAR(model_average(vec({1, 1}), vec({0.3, 0.4}), vec({0.5, 0.5}))
                  .unconditional,
              0.35, 1e-14);
  const Vec h = holm(vec({0.01, 0.04, 0.03}));
  EXPECT_LT((h - vec({0.03, 0.06, 0.06})).norm(), 1e-14);
  const Vec b = benjamini_hochberg(vec({0.01, 0.04, 0.03}));
  EXPECT_LT((b - vec({0.03, 0.04, 0.04})).norm(), 1e-14);
}

TEST(Statistics, RunsTestIsExact) {
  const std::vector<double> few{1, 1, 1, 1, -1, -1, -1, -1};
  const std::vector<double> many{1, -1, 1, -1, 1, -1, 1, -1};
  EXPECT_EQ(runs_test(few).runs, 2);
  EXPECT_NEAR(runs_test(few).p, 4.0 / 70, 1e-12);
  EXPECT_EQ(runs_test(many).runs, 8);
  EXPECT_NEAR(runs_test(many).p, 4.0 / 70, 1e-12);
  EXPECT_TRUE(std::isnan(runs_test(std::vector<double>{1, 1, 1}).p));
}

TEST(Statistics, ShapiroWilkAsScipy) {
  const std::vector<std::pair<std::vector<double>, double>> cases{
      {{2.0409, -2.5557, 0.4181}, 0.6789726694001117},
      {{-0.5678, -0.4526, -0.2156, -2.02, -0.2319}, 0.01554689876559107},
      {{-0.8652, 3.323, 0.2258, -0.3526, -0.2813, -0.668, -1.0552, -0.3908,
        0.4819, -0.2386, 0.9578},
       0.005851036500730268},
      {{-0.1998, 0.0243, 1.5458, 0.5451, -0.5052, -0.1828, 0.5405, 1.9351,
        -0.2696, -0.2436, 1.0023, -0.8865},
       0.2928337169390272},
      {{-0.0248, 0.6874, 0.1955,   0.0008,  0.3009,  -22.6211, 1.0653,  -0.8838,
        -4.6459, 0.0211, 0.3438,   -0.088,  -1.2472, 0,        -0.0001, 2.777,
        0.4175,  0.0073, 1.3737,   -0.0087, -0.7938, 0.1992,   0.1977,  -0.0099,
        -0.4797, 0.012,  -15.5108, 0.3287,  0.1186,  -4.4017},
       3.6790691766912046e-09}};
  for (const auto& [x, p] : cases)
    EXPECT_NEAR(shapiro_wilk_p(x) / p, 1.0, 1e-5) << x.size();
  std::vector<double> sine;
  for (int i = 0; i < 200; ++i) sine.push_back(std::sin(i * 1.7) + 0.001 * i);
  EXPECT_NEAR(shapiro_wilk_p(sine) / 1.2642284730089161e-09, 1.0, 1e-4);
  EXPECT_TRUE(std::isnan(shapiro_wilk_p(std::vector<double>{1, 2})));
}

TEST(Statistics, KendallTauB) {
  const std::vector<double> a{1, 2, 3, 4}, up{10, 20, 30, 40}, down{4, 3, 2, 1};
  EXPECT_DOUBLE_EQ(kendall_tau(a, up), 1.0);
  EXPECT_DOUBLE_EQ(kendall_tau(a, down), -1.0);
  const std::vector<double> x{1, 2, 2, 3, 5, 4, 4}, y{2, 1, 3, 3, 4, 6, 5};
  EXPECT_NEAR(kendall_tau(x, y), 0.6155870112510923, 1e-14);
}

TEST(Statistics, SeverityAndBestCompromise) {
  EXPECT_NEAR(exceedance_z(0.3173105078629141), 1.0, 1e-9);
  EXPECT_NEAR(exceedance_z(0.0455002638963584), 2.0, 1e-9);
  EXPECT_NEAR(exceedance_z(1.0), 0.0, 1e-12);
  EXPECT_EQ(exceedance_z(0.0), kInf);
  EXPECT_NEAR(normal_isf(0.0005), 3.2905267314918945, 1e-12);
  EXPECT_DOUBLE_EQ(window_z(0.45, 0.40, 0.48, 0.01), 0.0);
  EXPECT_NEAR(window_z(0.52, 0.40, 0.48, 0.01), 4.0, 1e-12);
  EXPECT_NEAR(window_z(0.30, 0.40, 0.48, 0.05), 2.0, 1e-12);
  const Grade gross{4.1, 1, 30}, marginal{2.6, 2, 50}, a{3, 2, 40}, b{3, 1, 60},
      c{3, 1, 55};
  EXPECT_EQ(best_compromise(std::vector<Grade>{gross, marginal}), 1);
  EXPECT_EQ(best_compromise(std::vector<Grade>{a, b, c}), 2);
  EXPECT_EQ(best_compromise(std::vector<Grade>{}), -1);
}
