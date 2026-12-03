// The figures of the report, drawn from the records of the report fixture, and
// the ROOT file of the main sweep.
#include <TFile.h>
#include <TTree.h>
#include <gtest/gtest.h>

#include <filesystem>
#include <memory>
#include <string>

#include "analysis/report.hpp"
#include "root/figures.hpp"

namespace fs = std::filesystem;
using namespace qgem;

TEST(Figures, EveryFigureOfTheFixtureAndTheRootFile) {
  const std::string source = QGEM_SOURCE_DIR;
  const auto sweeps = analysis::load_sweeps(source + "/tests/data/report");
  const auto report =
      analysis::build_report(sweeps, source + "/tests/data/pdg-subset.sqlite");
  const fs::path out = fs::temp_directory_path() / "qgem-figures-test";
  fs::remove_all(out);

  const int n = figures::write_figures(report, sweeps, out.string());
  EXPECT_EQ(n, 21);
  for (const char* name :
       {"selection",      "floor_intervals",      "ranking_floor",
        "loo_vs_floor",   "alpha_s_forms",        "residuals_ccbar",
        "residuals_bbar", "spectrum_ccbar",       "spectrum_bbar",
        "pulls_best",     "parameters",           "minimizers",
        "error_methods",  "learning_curves",      "basis_grid",
        "model_weights",  "averaged_predictions", "criteria_tau",
        "widths",         "wavefunctions",        "model_limits"})
    for (const char* ext : {".pdf", ".png"}) {
      const fs::path file = out / "figures" / (std::string(name) + ext);
      ASSERT_TRUE(fs::exists(file)) << file;
      EXPECT_GT(fs::file_size(file), 2000u) << file;
    }

  const std::string root = (out / "sweep.root").string();
  figures::write_root_file(report, sweeps, root);
  const std::unique_ptr<TFile> file(TFile::Open(root.c_str()));
  ASSERT_TRUE(file && !file->IsZombie());
  const auto* fits = file->Get<TTree>("fits");
  const auto* states = file->Get<TTree>("states");
  ASSERT_TRUE(fits && states);
  EXPECT_EQ(fits->GetEntries(),
            2 * static_cast<long long>(report.table("ranking").size()));
  EXPECT_GT(states->GetEntries(), fits->GetEntries());
  fs::remove_all(out);
}
