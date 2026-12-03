// qs: the one command line of the engine.
//   qs fit [options]        a fit with its errors and tests (qs fit --help)
//   qs few [options]        a baryon or tetraquark (apps/few.cpp)
//   qs study <name> [...]   evaluations at given parameters (apps/study.cpp)
//   qs run request.json     the request objects of the C interface and the
//                           bindings (`qs run -`: standard input)
//   qs selection <results> [--rule pm] [--pdg file] [--csv out.csv]
//   qs report <results> [--out dir] [--pdg file]
//   qs multiquark|al1 [--results dir] [--out dir] [--jobs n] [--only regex]
//   qs sweep <name|all> [--results dir] [--jobs n] [--only regex] [--pdg file]
//                        [--list]
//   qs sweep stop [--results dir]
//   qs version
#include <algorithm>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <thread>

#include "analysis/multiquark.hpp"
#include "analysis/report.hpp"
#include "analysis/sweeps.hpp"
#include "api/engine.hpp"
#include "api/value.hpp"
#include "apps/commands.hpp"
#include "core/paths.hpp"
#include "data/pdg.hpp"
#ifdef QGEM_HAVE_ROOT
#include "root/figures.hpp"
#endif

namespace qgem::cli {

std::string data_root() {
  const char* env = std::getenv("QS_ROOT");
  std::error_code ec;
  const std::string exe =
      std::filesystem::read_symlink("/proc/self/exe", ec).string();
  return ::qgem::data_root(env ? env : "", QGEM_SOURCE_DIR, exe,
                           QGEM_INSTALL_DATADIR);
}

}  // namespace qgem::cli

namespace {

using qgem::api::Value;

// the model-selection rule over the records of a sweep, as a table
int selection(int argc, char** argv) {
  Value req = Value::object();
  req.set("task", "selection");
  req.set("results", argv[2]);
  std::string csv;
  for (int i = 3; i < argc; i += 2) {
    const std::string key = argv[i];
    if (i + 1 >= argc ||
        (key != "--rule" && key != "--pdg" && key != "--csv")) {
      std::cerr << "qs selection: bad option " << key << "\n";
      return 2;
    }
    if (key == "--csv")
      csv = argv[i + 1];
    else
      req.set(key.substr(2), argv[i + 1]);
  }
  const Value answer = Value::parse(qgem::api::run_text(req.dump()));
  if (!answer.at("ok").boolean()) {
    std::cerr << "qs: " << answer.at("error").str() << "\n";
    return 1;
  }
  const Value& r = answer.at("result");
  if (!csv.empty()) {
    std::ofstream f(csv, std::ios::binary);
    f << r.at("csv").str();
    if (!f) {
      std::cerr << "qs: cannot write " << csv << "\n";
      return 1;
    }
  }
  for (const auto& [system, x] : r.at("floors_mev").members())
    std::cout << "declared mass error " << system << ": "
              << x.at("value").number() << " MeV\n";
  for (const auto& row : r.at("rows").items())
    std::cout << row.at("verdict").str() << "  " << row.at("tag").str()
              << "  failed checks " << row.at("n_fail").integer() << "  AIC "
              << row.at("aic").number() << "\n";
  const auto name = [&](const char* key) {
    const Value& v = r.at(key);
    return v.is_null() ? std::string("none") : v.str();
  };
  std::cout << "winner: " << name("winner")
            << "\nbest compromise: " << name("best_compromise") << "\n";
  return 0;
}

// this binary, which the sweeps and the multiquark runs start again
std::string self() {
  return std::filesystem::canonical("/proc/self/exe").string();
}

// the sweeps over the model configurations
int sweep(int argc, char** argv) {
  const std::string name = argv[2];
  // the frozen copy of the binary that runs the jobs finds config/ through it
  ::setenv("QS_ROOT", qgem::cli::data_root().c_str(), 0);
  qgem::analysis::RunOptions opt;
  opt.qs = self();
  opt.jobs =
      std::max(1, static_cast<int>(std::thread::hardware_concurrency()) - 2);
  opt.stoppable = true;
  bool list = false;
  for (int i = 3; i < argc; ++i) {
    const std::string key = argv[i];
    if (key == "--list") {
      list = true;
      continue;
    }
    if (i + 1 >= argc) throw std::invalid_argument(key + ": value missing");
    const std::string value = argv[++i];
    if (key == "--results")
      opt.results = value;
    else if (key == "--jobs")
      opt.jobs = std::stoi(value);
    else if (key == "--only")
      opt.only = value;
    else if (key == "--pdg")
      opt.pdg = value;
    else
      throw std::invalid_argument("bad option " + key);
  }
  if (name == "stop") {
    qgem::analysis::stop_sweeps(opt.results);
    return 0;
  }
  if (list) {
    for (const auto& j :
         qgem::analysis::sweep_jobs(opt.results, name, opt.only)) {
      std::cout << j.tag;
      for (const auto& a : j.args) std::cout << '\t' << a;
      std::cout << '\n';
    }
    return 0;
  }
  return qgem::analysis::run_sweeps(name, opt) == 0 ? 0 : 1;
}

// the tables of the report from the records of the sweeps
int report(int argc, char** argv) {
  std::string results = argv[2], out = "docs/report";
  std::string pdg = "data/pdg-2026.0.sqlite";
  for (int i = 3; i < argc; i += 2) {
    const std::string key = argv[i];
    if (i + 1 >= argc || (key != "--out" && key != "--pdg"))
      throw std::invalid_argument("bad option " + key);
    (key == "--out" ? out : pdg) = argv[i + 1];
  }
  const auto sweeps = qgem::analysis::load_sweeps(results);
  const auto r = qgem::analysis::build_report(sweeps, pdg);
  qgem::analysis::write_report(r, out);
  std::cout << "report in " << out << ": " << r.tables.size() << " tables, "
            << (r.has_winner ? "winner " : "best compromise ") << r.selected
            << "\n";
#ifdef QGEM_HAVE_ROOT
  const int n = qgem::figures::write_figures(r, sweeps, out);
  const std::string file = results + "/qgem_sweep.root";
  qgem::figures::write_root_file(r, sweeps, file);
  std::cout << n << " figures in " << out << "/figures, " << file << "\n";
#else
  std::cout << "no figures: built without CERN ROOT\n";
#endif
  return 0;
}

// baryons and tetraquarks of the models of the sweep
int multiquark(int argc, char** argv, bool al1) {
  qgem::analysis::FewOptions opt;
  opt.qs = self();
  if (al1) opt.jobs = 1;
  for (int i = 2; i < argc; i += 2) {
    const std::string key = argv[i];
    if (i + 1 >= argc) throw std::invalid_argument(key + ": value missing");
    const std::string value = argv[i + 1];
    if (key == "--results")
      opt.results = value;
    else if (key == "--out")
      opt.out = value;
    else if (key == "--jobs")
      opt.jobs = std::stoi(value);
    else if (key == "--only" && !al1)
      opt.only = value;
    else
      throw std::invalid_argument("bad option " + key);
  }
  if (al1)
    qgem::analysis::run_al1(opt);
  else
    qgem::analysis::run_multiquark(opt);
  return 0;
}

const char* const kUsage =
    "usage: qs fit [options]          (qs fit --help)\n"
    "       qs few [options]\n"
    "       qs study gi-levels|complex-levels|contact-r0 [options]\n"
    "       qs run <request.json | ->\n"
    "       qs selection <results> [--rule pm|apriori|...] "
    "[--pdg file] [--csv out.csv]\n"
    "       qs report <results> [--out dir] [--pdg file]\n"
    "       qs multiquark|al1 [--results dir] [--out dir] [--jobs n]\n"
    "       qs sweep <name|all|stop> [--results dir] [--jobs n] "
    "[--only regex] [--pdg file] [--list]\n"
    "       qs version\n"
    "options and request objects: "
    "https://leventkaanoguz.com/Quarkonium-System/\n";

}  // namespace

int main(int argc, char** argv) {
  const std::string cmd = argc > 1 ? argv[1] : "";
  // `qs help`, `qs --help` and `qs <command> --help` for the commands that do
  // not print their own help
  const std::string second = argc > 2 ? argv[2] : "";
  if (cmd == "help" || cmd == "--help" ||
      (cmd != "fit" && (second == "--help" || second == "-h"))) {
    std::cout << kUsage;
    return 0;
  }
  if (cmd == "version") {
    std::cout << qgem::api::version() << "\n";
    return 0;
  }
  if (cmd == "fit") return qgem::cli::fit(argc - 1, argv + 1);
  if (cmd == "few") return qgem::cli::few(argc - 1, argv + 1);
  if (cmd == "study") return qgem::cli::study(argc - 1, argv + 1);
  if (cmd == "selection" && argc >= 3) return selection(argc, argv);
  if (cmd == "report" && argc >= 3) {
    try {
      return report(argc, argv);
    } catch (const std::exception& e) {
      std::cerr << "qs report: " << e.what() << "\n";
      return 2;
    }
  }
  if (cmd == "multiquark" || cmd == "al1") {
    try {
      return multiquark(argc, argv, cmd == "al1");
    } catch (const std::exception& e) {
      std::cerr << "qs " << cmd << ": " << e.what() << "\n";
      return 2;
    }
  }
  if (cmd == "sweep" && argc >= 3) {
    try {
      return sweep(argc, argv);
    } catch (const std::exception& e) {
      std::cerr << "qs sweep: " << e.what() << "\n";
      return 2;
    }
  }
  if (cmd != "run" || argc != 3) {
    std::cerr << kUsage;
    return 2;
  }
  std::stringstream text;
  if (std::string(argv[2]) == "-") {
    text << std::cin.rdbuf();
  } else {
    std::ifstream f(argv[2]);
    if (!f) {
      std::cerr << "qs: cannot read " << argv[2] << "\n";
      return 2;
    }
    text << f.rdbuf();
  }
  const std::string out = qgem::api::run_text(text.str());
  std::cout << out << "\n";
  return out.rfind("{\"ok\":true", 0) == 0 ? 0 : 1;
}
