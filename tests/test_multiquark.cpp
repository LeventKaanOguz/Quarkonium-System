// The multiquark tables in C++ against those of v1.4: tests/data/multiquark
// holds the CSV files the Python scripts wrote, and the LaTeX tables and the
// text made from them.
#include <gtest/gtest.h>

#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

#include "analysis/multiquark.hpp"
#include "analysis/records.hpp"

using namespace qgem::analysis;
using qgem::api::Value;
namespace fs = std::filesystem;

namespace {
const std::string kRoot = QGEM_SOURCE_DIR;
const std::string kData = kRoot + "/tests/data/multiquark";

std::string slurp_text(const std::string& path) {
  std::ifstream f(path, std::ios::binary);
  std::stringstream s;
  s << f.rdbuf();
  std::string out;
  for (char c : s.str())
    if (c != '\r') out += c;
  return out;
}

// the rows of a CSV file with its numbers as numbers
Rows numeric(const std::string& name) {
  Rows out;
  for (const auto& row : read_csv(kData + "/data/" + name + ".csv")) {
    Value r = Value::object();
    for (const auto& [k, v] : row.members()) {
      const std::string& s = v.str();
      if (s.empty()) continue;
      char* end = nullptr;
      const double x = std::strtod(s.c_str(), &end);
      r.set(k, *end ? Value(s) : Value(x));
    }
    out.push_back(std::move(r));
  }
  return out;
}

std::vector<std::string> lines_from(const std::string& text,
                                    const std::string& first) {
  std::istringstream in(text.substr(text.find(first)));
  std::vector<std::string> out;
  for (std::string l; std::getline(in, l);) out.push_back(l);
  return out;
}
}  // namespace

TEST(Multiquark, TablesOfTheNotesAsInV14) {
  const std::string out =
      (fs::temp_directory_path() / "qgem_multiquark_test").string();
  fs::remove_all(out);
  fs::create_directories(out);
  fs::copy(kData + "/data", out + "/data");
  const auto written = write_notes_tex(out);
  EXPECT_EQ(written.size(), 6u);
  for (const auto& name : written)
    EXPECT_EQ(slurp_text(out + "/tex/" + name),
              slurp_text(kData + "/tex/" + name))
        << name;
  fs::remove_all(out);
}

TEST(Multiquark, TextAsInV14) {
  const std::string text = multiquark_markdown(
      numeric("multiquark_baryons"), numeric("multiquark_tetraquarks"),
      numeric("multiquark_stabilisation"));
  const std::string from = "## Baryons (ground states)";
  const auto got = lines_from(text, from);
  const auto want = lines_from(slurp_text(kData + "/multiquark.md"), from);
  ASSERT_EQ(got.size(), want.size());
  for (std::size_t i = 0; i < want.size(); ++i)
    EXPECT_EQ(got[i], want[i]) << "line " << i + 1;
}

TEST(Multiquark, JobsOfAConfiguration) {
  const Records main = load_records(kRoot + "/tests/data/report/main");
  const auto reference =
      multiquark_jobs(kMultiquarkReference, main.at(kMultiquarkReference));
  EXPECT_EQ(reference.size(), 36u);
  EXPECT_EQ(
      multiquark_jobs("B-apt-coff-first", main.at("B-apt-coff-first")).size(),
      28u);
  // the parameters go to the solver without loss
  const auto& args = reference.front().args;
  const auto theta =
      main.at(kMultiquarkReference).at("systems").items().at(0).at("theta");
  bool found = false;
  for (std::size_t i = 0; i + 1 < args.size(); ++i)
    if (args[i] == "--theta" && args[i + 1].starts_with("c:")) {
      found = true;
      EXPECT_EQ(std::stod(args[i + 1].substr(2)), theta.items().at(0).number());
    }
  EXPECT_TRUE(found);
  EXPECT_EQ(stabilisation_jobs(main.at(kMultiquarkReference)).size(), 8u);
  EXPECT_EQ(al1_jobs().size(), 32u);
}
