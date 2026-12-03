// The model-selection rule in C++ against the Python rule of v1.4: the records
// of the physical set (tests/data/selection, cut from the sweep) must give
// docs/report/data/selection.csv byte for byte.
#include <gtest/gtest.h>

#include <cmath>
#include <fstream>
#include <sstream>
#include <string>

#include "analysis/records.hpp"
#include "analysis/selection.hpp"
#include "api/engine.hpp"
#include "api/value.hpp"

using namespace qgem;
using namespace qgem::analysis;
using qgem::api::Value;

namespace {
const std::string kRoot = QGEM_SOURCE_DIR;
const std::string kData = kRoot + "/tests/data/selection";
const std::string kPdg = kRoot + "/tests/data/pdg-subset.sqlite";

std::string slurp(const std::string& path) {
  std::ifstream f(path, std::ios::binary);
  std::stringstream s;
  s << f.rdbuf();
  std::string text = s.str(), out;
  for (char c : text)  // git may store the CSV with either line ending
    if (c != '\r') out += c;
  return out;
}
}  // namespace

TEST(Selection, PhysicalSetAndDeclaredErrors) {
  const Records main = load_records(kData + "/main");
  const auto tags = physical_set(main);
  EXPECT_EQ(tags.size(), 19u);
  const auto pm = pooled_floors(main, tags);
  EXPECT_NEAR(pm[0], 13.302771873133127, 1e-8);
  EXPECT_NEAR(pm[1], 3.8675335217250475, 1e-8);
  const auto a = apriori_floors(main, tags);
  EXPECT_NEAR(a[0].value, 15.909423181016148, 1e-8);
  EXPECT_NEAR(a[0].lo, 14.642510489519335, 1e-6);
  EXPECT_NEAR(a[0].hi, 17.576861626837758, 1e-6);
  EXPECT_NEAR(a[1].value, 3.322883459748298, 1e-8);
  EXPECT_NEAR(a[1].lo, 3.0930327027295093, 1e-6);
  EXPECT_NEAR(a[1].hi, 3.602098842682065, 1e-6);
}

TEST(Selection, ReproducesTheTableOfThePythonRule) {
  Value req = Value::object();
  req.set("task", "selection").set("results", kData).set("pdg", kPdg);
  const Value answer = Value::parse(api::run_text(req.dump()));
  ASSERT_TRUE(answer.at("ok").boolean()) << answer.dump().substr(0, 400);
  const Value& r = answer.at("result");
  EXPECT_TRUE(r.at("winner").is_null());
  EXPECT_EQ(r.at("best_compromise").str(), "B-apt-coff-first");
  std::string csv;
  for (char c : r.at("csv").str())
    if (c != '\r') csv += c;
  std::istringstream got(csv), want(slurp(kData + "/expected.csv"));
  std::string g, w;
  int line = 0;
  while (std::getline(want, w)) {
    ASSERT_TRUE(static_cast<bool>(std::getline(got, g))) << "short table";
    EXPECT_EQ(g, w) << "line " << ++line;
  }
  EXPECT_FALSE(static_cast<bool>(std::getline(got, g))) << "long table";
}
