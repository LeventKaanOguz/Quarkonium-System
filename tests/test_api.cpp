// The request interface: JSON values, tasks, the C interface.
#include <gtest/gtest.h>

#include <cmath>
#include <string>
#include <vector>

#include "api/engine.hpp"
#include "api/value.hpp"
#include "capi/qs.h"

using qgem::api::Value;

namespace {

Value ok(const std::string& request) {
  const Value out = Value::parse(qgem::api::run_text(request));
  EXPECT_TRUE(out.at("ok").boolean()) << out.dump();
  return out.at("result");
}
std::string error(const std::string& request) {
  const Value out = Value::parse(qgem::api::run_text(request));
  EXPECT_FALSE(out.at("ok").boolean()) << out.dump();
  return out.str("error", "");
}

const char* kFitted =
    R"({"family":"A","theta":{"c":{"m":1.46,"alpha_s":0.53,"b":0.15,
        "sigma":1.2},"b":{"m":4.77,"alpha_s":0.37,"b":0.18,"sigma":2.0}}})";

TEST(ApiValue, RoundTripAndDoublesExact) {
  const std::string text =
      R"({"a":[1,2.5,-3e-07],"b":"x\"\n\u00e9","c":{"d":null,"e":true}})";
  const Value v = Value::parse(text);
  EXPECT_EQ(Value::parse(v.dump()).dump(), v.dump());
  const double x = 0.1 + 0.2;
  EXPECT_EQ(Value::parse(Value(x).dump()).number(), x);
  EXPECT_EQ(Value(std::nan("")).dump(), "null");
  EXPECT_EQ(v.at("b").str(), "x\"\n\xc3\xa9");
}

TEST(ApiValue, InvalidTextIsRefused) {
  for (const char* bad : {"", "{", "[1,]", "{\"a\":1,}", "01x", "\"\\q\"",
                          "{\"a\":1} 2", "{\"a\":1,\"a\":2}", "nan"})
    EXPECT_THROW(Value::parse(bad), std::invalid_argument) << bad;
  EXPECT_THROW(Value::parse(std::string(100000, '[')), std::invalid_argument);
}

TEST(Api, VersionAndUnknownInput) {
  EXPECT_STREQ(qs_version(), qgem::api::version());
  ok(R"({"task":"version"})");
  EXPECT_NE(error(R"({"task":"dance"})").find("task"), std::string::npos);
  EXPECT_NE(error(R"({"task":"spectrum","particles":["c","c~"],
                      "model":{"family":"AL1"},"leves":2})")
                .find("leves"),
            std::string::npos);
  error("not json");
  error(
      R"({"task":"spectrum","particles":["t","t~"],"model":{"family":"AL1"}})");
}

TEST(Api, SpectrumAndSystemAgreeForSWaves) {
  // the fitted model through the two solvers of one request interface: the
  // spin-spin term of an S wave is in H in both
  for (const char* particles : {R"(["c","c~"])", R"(["b","c~"])"})
    for (int S : {0, 1}) {
      const std::string common =
          std::string(R"("model":)") + kFitted + R"(,"particles":)" + particles;
      const Value two =
          ok(R"({"task":"spectrum","L_max":0,"levels":2,)" + common + "}");
      const Value n =
          ok(R"({"task":"system","S":)" + std::to_string(S) +
             R"(,"basis":{"n":30,"r1":0.03,"rmax":30},"levels":2,)" + common +
             "}");
      int found = 0;
      for (const Value& s : two.at("states").items())
        if (s.at("S").integer() == S) {
          const int k = s.at("n").integer();
          EXPECT_NEAR(s.at("mass_GeV").number(),
                      n.at("levels").items().at(k).at("mass_GeV").number(),
                      2e-5)
              << particles << " S=" << S << " n=" << k;
          ++found;
        }
      EXPECT_EQ(found, 2);
    }
}

TEST(Api, SpectrumHasEveryPartialWave) {
  const Value r = ok(
      R"({"task":"spectrum","model":{"family":"AL1"},"particles":["c","c~"],
          "L_max":2,"levels":1})");
  ASSERT_EQ(r.at("states").items().size(), 6u);
  EXPECT_TRUE(r.at("jm_degenerate").boolean());
  double last = 0;
  for (const Value& s : r.at("states").items())
    if (s.at("S").integer() == 1) {
      EXPECT_GT(s.at("mass_GeV").number(), last);  // 1S < 1P < 1D
      last = s.at("mass_GeV").number();
    }
}

TEST(CApi, TypedCalls) {
  const char* al1 = R"({"family":"AL1"})";
  EXPECT_NEAR(qs_meson_mass(al1, 'c', 'c', 0, 1, 0), 3.101, 1.5e-3);
  // at r = 100 GeV^-1 only lambda r - kappa/r - Lambda is left
  EXPECT_NEAR(qs_potential(al1, 'c', 'c', 1, 100.0),
              0.1653 * 100 - 0.5069 / 100 - 0.8321, 1e-12);
  EXPECT_TRUE(std::isnan(qs_meson_mass(al1, 'x', 'c', 0, 1, 0)));
  EXPECT_STRNE(qs_last_error(), "");
  EXPECT_TRUE(std::isnan(qs_potential(nullptr, 'c', 'c', 1, 1.0)));

  const std::string req =
      R"({"task":"system","model":{"family":"AL1"},"particles":["c","c~"],
          "S":1,"basis":{"n":20,"r1":0.03,"rmax":25}})";
  std::vector<double> m(2);
  ASSERT_EQ(qs_system_masses(req.c_str(), m.data(), 2), 2);
  EXPECT_NEAR(m[0], 3.101, 1.5e-3);
  EXPECT_EQ(qs_system_masses("{}", m.data(), 2), -1);

  char* out = qs_run(R"({"task":"models"})");
  ASSERT_NE(out, nullptr);
  EXPECT_NE(std::string(out).find("AP2"), std::string::npos);
  qs_free(out);
  out = qs_run(nullptr);
  EXPECT_NE(std::string(out).find("\"ok\":false"), std::string::npos);
  qs_free(out);
}

}  // namespace
