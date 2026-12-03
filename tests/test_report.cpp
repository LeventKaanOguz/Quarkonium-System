// The report in C++ against the Python analysis of v1.4 on the same records:
// tests/data/report is cut from the sweeps (make_report_fixture.py), and
// tests/data/report/expected holds what analysis/analyze.py wrote from it.
//
// Three differences are intended: the label "fit mu_s" (Python wrote
// "fitmu_s"), the sign of an unconstrained direction (here its largest
// component is positive), and round-off (the largest error of the norm of the
// rebuilt wave functions).
#include <gtest/gtest.h>
#include <unistd.h>

#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

#include "analysis/report.hpp"
#include "analysis/states.hpp"

using namespace qgem::analysis;
namespace fs = std::filesystem;

namespace {
const std::string kRoot = QGEM_SOURCE_DIR;
const std::string kData = kRoot + "/tests/data/report";
const std::string kPdg = kRoot + "/tests/data/pdg-subset.sqlite";

std::string slurp(const std::string& path) {
  std::ifstream f(path, std::ios::binary);
  std::stringstream s;
  s << f.rdbuf();
  std::string out;
  for (char c : s.str())  // git may store the files with either line ending
    if (c != '\r') out += c;
  return out;
}

std::string replaced(std::string s, const std::string& what,
                     const std::string& with) {
  for (auto at = s.find(what); at != std::string::npos;
       at = s.find(what, at + with.size()))
    s.replace(at, what.size(), with);
  return s;
}

std::vector<std::string> lines_of(const std::string& text) {
  std::istringstream in(text);
  std::vector<std::string> out;
  for (std::string l; std::getline(in, l);) out.push_back(l);
  return out;
}

// the cells of one CSV line (quoted cells may hold commas)
std::vector<std::string> cells(const std::string& line) {
  std::vector<std::string> out(1);
  bool quoted = false;
  for (std::size_t i = 0; i < line.size(); ++i) {
    const char c = line[i];
    if (c == '"') {
      if (quoted && i + 1 < line.size() && line[i + 1] == '"')
        out.back() += line[++i];
      else
        quoted = !quoted;
    } else if (c == ',' && !quoted) {
      out.emplace_back();
    } else {
      out.back() += c;
    }
  }
  return out;
}

// "+0.26·b -1.00·alpha2" with every sign turned over
std::string negated(std::string s) {
  for (std::size_t i = 0; i < s.size(); ++i)
    if ((s[i] == '+' || s[i] == '-') && (i == 0 || s[i - 1] == ' '))
      s[i] = s[i] == '+' ? '-' : '+';
  return s;
}

bool same_cell(const std::string& got, const std::string& want) {
  if (got == want) return true;
  if (got.find("·") != std::string::npos) return got == negated(want);
  char *end_got = nullptr, *end_want = nullptr;
  const double a = std::strtod(got.c_str(), &end_got);
  const double b = std::strtod(want.c_str(), &end_want);
  if (got.empty() || want.empty() || *end_got || *end_want) return false;
  // the files carry six digits
  return std::fabs(a - b) <= 2e-5 * std::fabs(b) + 1e-8;
}

class ReportParity : public ::testing::Test {
 protected:
  static void SetUpTestSuite() {
    report = new Report(build_report(load_sweeps(kData), kPdg));
    // one directory per process: ctest runs the tests side by side
    out = (fs::temp_directory_path() /
           ("qgem_report_test." + std::to_string(::getpid())))
              .string();
    fs::remove_all(out);
    write_report(*report, out);
  }
  static void TearDownTestSuite() {
    fs::remove_all(out);
    delete report;
  }
  static Report* report;
  static std::string out;
};
Report* ReportParity::report = nullptr;
std::string ReportParity::out;

}  // namespace

TEST_F(ReportParity, TablesAsThePythonAnalysisWroteThem) {
  int files = 0;
  for (const auto& entry : fs::directory_iterator(kData + "/expected")) {
    if (entry.path().extension() != ".csv") continue;
    const std::string name = entry.path().filename().string();
    SCOPED_TRACE(name);
    ++files;
    const auto want =
        lines_of(replaced(slurp(entry.path().string()), "fitmu_s", "fit mu_s"));
    const auto got = lines_of(slurp(out + "/data/" + name));
    ASSERT_EQ(got.size(), want.size());
    int bad = 0;
    for (std::size_t i = 0; i < want.size() && bad < 5; ++i) {
      const auto g = cells(got[i]), w = cells(want[i]);
      ASSERT_EQ(g.size(), w.size()) << "line " << i + 1;
      for (std::size_t k = 0; k < w.size(); ++k)
        if (!same_cell(g[k], w[k])) {
          ADD_FAILURE() << "line " << i + 1 << ", column " << k + 1 << ": "
                        << g[k] << " instead of " << w[k];
          ++bad;
        }
    }
  }
  EXPECT_EQ(files, 39);
  EXPECT_EQ(report->tables.size(), 39u);
}

TEST_F(ReportParity, TextAsThePythonAnalysisWroteIt) {
  // the two changes of wording: a label, and the file that holds the rule
  const auto want = lines_of(replaced(
      replaced(slurp(kData + "/expected/tables.md"), "fitmu_s", "fit mu_s"),
      "analysis/selection.py", "src/analysis/selection.cpp"));
  // and one added sentence, on which Minos errors are listed
  const std::string note =
      "Minos errors are blank where the one-start Minuit2 run is not valid or "
      "ends in another minimum than the fit (floors differing by more than "
      "5 %).\n\n";
  const std::string text = slurp(out + "/tables.md");
  ASSERT_NE(text.find(note), std::string::npos);
  const auto got = lines_of(replaced(text, note, ""));
  ASSERT_EQ(got.size(), want.size());
  int bad = 0;
  for (std::size_t i = 1; i < want.size() && bad < 5; ++i) {  // not the title
    if (got[i] == want[i]) continue;
    if (want[i].find("max |norm") != std::string::npos) continue;
    // a line of the table of unconstrained directions
    if (want[i].find("·") != std::string::npos) {
      const auto cut = [](const std::string& l) {
        std::vector<std::string> c(1);
        for (char ch : l)
          if (ch == '|')
            c.emplace_back();
          else
            c.back() += ch;
        for (auto& x : c)
          if (x.size() > 2) x = x.substr(1, x.size() - 2);
        return c;
      };
      const auto g = cut(got[i]), w = cut(want[i]);
      bool same = g.size() == w.size();
      for (std::size_t k = 0; same && k < w.size(); ++k)
        same = same_cell(g[k], w[k]);
      if (same) continue;
    }
    ADD_FAILURE() << "line " << i + 1 << ":\n  " << got[i] << "\n  " << want[i];
    ++bad;
  }
}

TEST_F(ReportParity, EveryStateOfEveryModelWithBothErrors) {
  const Sweeps s = load_sweeps(kData);
  std::size_t states = 0;
  for (const auto& [tag, run] : s.main)
    for (const auto& system : run.at("systems").items())
      states += system.at("states").items().size();
  ASSERT_EQ(report->states.size(), states);
  int fitted = 0, bc = 0;
  for (const auto& r : report->states) {
    if (r.at("system").str() == "bc") {
      ++bc;
      EXPECT_EQ(r.at("jpc").str().size(), 2u);  // no charge conjugation
      EXPECT_TRUE(r.at("converged").is_null());
      EXPECT_TRUE(r.at("sigma_PM_MeV").is_null());
      continue;
    }
    ++fitted;
    EXPECT_EQ(r.at("jpc").str().size(), 3u);
    EXPECT_FALSE(r.at("converged").str().empty());
    EXPECT_GT(r.at("sigma_PM_MeV").number(), 0);
    // the fixture has too few models for the pooled declared error
    EXPECT_TRUE(r.at("sigma_th_MeV").is_null());
  }
  EXPECT_GT(fitted, 0);
  EXPECT_GT(bc, 0);
  // with enough models (here: the physical set twice) it is the pooled floor
  auto twice = report->physical;
  twice.insert(twice.end(), report->physical.begin(), report->physical.end());
  const auto floors = qgem::analysis::apriori_floors(s.main, twice);
  const auto rows =
      qgem::analysis::state_rows(s.main, {}, report->physical, twice);
  for (const auto& r : rows)
    if (r.at("system").str() == "bbar") {
      EXPECT_DOUBLE_EQ(r.at("sigma_th_MeV").number(), floors[1].value);
    }
  EXPECT_NE(slurp(out + "/states.md").find("| J^PC |"), std::string::npos);
  EXPECT_FALSE(slurp(out + "/data/states.csv").empty());
}

TEST(Report, LogTailOfChiSquared) {
  // scipy.stats.chi2.logsf; the last one underflows there
  EXPECT_NEAR(chi2_log_sf(0.5, 1), -0.7350111298370846, 1e-12);
  EXPECT_NEAR(chi2_log_sf(3, 10), -0.018750635779926784, 1e-12);
  EXPECT_NEAR(chi2_log_sf(30, 9), -7.731645124901993, 1e-10);
  EXPECT_NEAR(chi2_log_sf(500, 4), -244.47454706086822, 1e-9);
  EXPECT_NEAR(chi2_log_sf(1e5, 16), -49932.78657336319, 1e-7);
  EXPECT_TRUE(std::isnan(chi2_log_sf(1, 0)));
}

TEST(Report, RefusesMissingResultsAndMixedBases) {
  EXPECT_THROW(load_sweeps(kData + "/nowhere"), std::invalid_argument);
  Sweeps s = load_sweeps(kData);
  qgem::api::Value config = s.cv.begin()->second.at("config");
  config.set("basis_n", 19);
  s.cv.begin()->second.set("config", config);
  EXPECT_THROW(build_report(s, kPdg), std::runtime_error);
}
