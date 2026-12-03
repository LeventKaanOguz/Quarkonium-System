// The sweeps: the job lists against those of analysis/sweep.py of v1.4 on the
// same records (tests/data/selection/jobs), and the resumable runner.
#include <gtest/gtest.h>
#include <unistd.h>

#include <filesystem>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

#include "analysis/records.hpp"
#include "analysis/sweeps.hpp"

using namespace qgem::analysis;
namespace fs = std::filesystem;

namespace {
const std::string kData =
    std::string(QGEM_SOURCE_DIR) + "/tests/data/selection";

std::vector<std::string> lines_of(const std::string& path) {
  std::ifstream f(path);
  std::vector<std::string> out;
  std::string line;
  while (std::getline(f, line)) out.push_back(line);
  return out;
}
std::string line(const Job& j) {
  std::string s = j.tag;
  for (const auto& a : j.args) s += '\t' + a;
  return s;
}
const Job* find(const std::vector<Job>& jobs, const std::string& tag) {
  for (const auto& j : jobs)
    if (j.tag == tag) return &j;
  return nullptr;
}
}  // namespace

TEST(Sweeps, ConfigurationsOfTheModels) {
  const auto c = configurations();
  EXPECT_EQ(c.size(), 80u);
  EXPECT_EQ(c.front().tag, "A-const-coff-none");
  EXPECT_EQ(label_of("D-gi-coff-s"), "D GI run (s free)");
  EXPECT_EQ(label_of("B-apt-con-smeared"), "B APT +c smeared");
}

TEST(Sweeps, JobListsOfThePythonRunner) {
  for (const char* sweep : {"floor2", "joint2", "apriori"}) {
    const auto want = lines_of(kData + "/jobs/" + sweep + ".tsv");
    const auto jobs = sweep_jobs(kData, sweep);
    ASSERT_EQ(jobs.size(), want.size()) << sweep;
    for (std::size_t i = 0; i < jobs.size(); ++i)
      EXPECT_EQ(line(jobs[i]), want[i]) << sweep << " " << i;
  }
}

TEST(Sweeps, JobsWithoutAnyRecord) {
  const std::string none = "/nonexistent";
  EXPECT_EQ(sweep_jobs(none, "lm").size(), 80u);
  EXPECT_EQ(sweep_jobs(none, "bgrid").size(), 50u);
  EXPECT_EQ(sweep_jobs(none, "cx").size(), 56u);
  EXPECT_EQ(sweep_jobs(none, "screen").size(), 16u);
  const auto one = sweep_jobs(none, "oneloop", "A-.*-ol2");
  ASSERT_EQ(one.size(), 1u);
  EXPECT_EQ(line(one[0]),
            "A-const-coff-first-ol2\t--fitter\tlm\t--model\tA\t--running\tconst"
            "\t--c\toff\t--spin\tfirst\t--one-loop\t--mu-ref\t2\t--multistart"
            "\t20\t--loo");
  const auto minuit = sweep_jobs(none, "minuit");
  EXPECT_EQ(minuit.front().args.front(), "--model");  // no --fitter lm
  EXPECT_TRUE(minuit.front().tag[0] == 'C' || minuit.front().tag[0] == 'D');
  EXPECT_NE(find(minuit, "D-gi-coff-fitmu-s"), nullptr);
  EXPECT_THROW(sweep_jobs(none, "nothing"), std::invalid_argument);
}

TEST(Sweeps, RunnerResumesAndCountsFailures) {
  const fs::path dir =
      fs::temp_directory_path() / ("qs-sweep-" + std::to_string(getpid()));
  fs::remove_all(dir);
  fs::create_directories(dir);
  const fs::path fake = dir / "fake-qgem";
  std::ofstream(fake) << "#!/bin/sh\n"
                         "while [ $# -gt 0 ]; do\n"
                         "  [ \"$1\" = --out ] && out=$2\n"
                         "  [ \"$1\" = B ] && exit 3\n"
                         "  shift\n"
                         "done\n"
                         "echo fitted; echo '{}' > \"$out\"\n";
  fs::permissions(fake, fs::perms::owner_all);
  RunOptions opt;
  opt.results = (dir / "results").string();
  opt.qgem = fake.string();
  opt.only = "^[AB]-const-coff-first$";
  opt.jobs = 2;
  EXPECT_EQ(run_sweeps("lm", opt), 1);  // model B fails
  const fs::path done = dir / "results" / "lm";
  EXPECT_TRUE(fs::exists(done / "A-const-coff-first.json"));
  EXPECT_FALSE(fs::exists(done / "B-const-coff-first.json"));
  EXPECT_EQ(lines_of((done / "A-const-coff-first.txt").string()),
            std::vector<std::string>{"fitted"});
  std::ofstream(done / "A-const-coff-first.txt") << "kept";
  EXPECT_EQ(run_sweeps("lm", opt), 1);  // A is not run again
  EXPECT_EQ(lines_of((done / "A-const-coff-first.txt").string()),
            std::vector<std::string>{"kept"});
  for (const auto& e : fs::directory_iterator(opt.results))
    EXPECT_TRUE(e.is_directory()) << e.path();  // no copy or pid file left
  fs::remove_all(dir);
}
