#include "analysis/multiquark.hpp"

#include <algorithm>
#include <array>
#include <atomic>
#include <charconv>
#include <cmath>
#include <cstdio>
#include <exception>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <limits>
#include <map>
#include <mutex>
#include <regex>
#include <set>
#include <stdexcept>
#include <thread>

#include "analysis/markdown.hpp"
#include "analysis/process.hpp"

namespace qgem::analysis {

namespace fs = std::filesystem;
using api::Value;
using Args = std::vector<std::string>;

namespace {

constexpr double kNaN = std::numeric_limits<double>::quiet_NaN();

const Args kBasis2{"--basis", "30,0.02,25"};
const Args kBasis3{"--basis", "12,0.05,8", "--random", "300"};
const Args kBasis4{"--basis", "6,0.08,6", "--rmax-cluster",
                   "15",      "--random", "200"};
const Args kBig3{"--basis", "16,0.03,10", "--random", "600"};
const Args kBig4{"--basis", "8,0.06,7", "--rmax-cluster",
                 "20",      "--random", "400"};
// rmax of the meson-meson coordinate (GeV^-1), the standard basis otherwise
const std::array<int, 4> kRange{8, 15, 30, 60};

struct Baryon {
  const char* name;
  const char* S;
};
const std::array<Baryon, 6> kBaryons{{{"ccc", "1.5"},
                                      {"bbb", "1.5"},
                                      {"ccb", "0.5"},
                                      {"ccb", "1.5"},
                                      {"bbc", "0.5"},
                                      {"bbc", "1.5"}}};
const std::array<const char*, 2> kTetra{"cccc", "bbbb"};

// Brown, Detmold, Meinel, Orginos, PRD 90, 094507 (2014), Table XVIII (MeV;
// statistical and systematic error)
const std::map<std::string, std::array<int, 3>> kLattice{
    {"ccc-S1.5", {4796, 8, 18}},  {"ccb-S0.5", {8007, 9, 20}},
    {"ccb-S1.5", {8037, 9, 20}},  {"bbc-S0.5", {11195, 8, 20}},
    {"bbc-S1.5", {11229, 8, 20}}, {"bbb-S1.5", {14366, 9, 20}}};

const char* const kReading =
    "* Baryons. No parameter is fitted to a baryon; the masses follow from "
    "each "
    "model's own charmonium and\n"
    "  bottomonium parameters with the pairwise colour factor −3/16 λ·λ,"
    " half the "
    "meson one for a quark pair (Casimir). The\n"
    "  15 models spread over 15–27 MeV for a given state. Against the one "
    "lattice calculation that covers\n"
    "  all six states, the median is within the lattice error for bbb and ccb, "
    "about one lattice error\n"
    "  (20 MeV) above it for ccc and one lattice error below it for bbc. The "
    "mixed-flavour states carry in\n"
    "  addition the interpolation systematic of the cb pair (13–44 MeV, "
    "depending on the model), as large as\n"
    "  or larger than the spread of the models. The basis is converged to "
    "better than 0.01 MeV.\n"
    "* Tetraquarks. In every model and spin the lowest level lies above the "
    "model's own lowest S-wave\n"
    "  two-meson threshold, its colour weight in |3̄3⟩ is within 0.003 of 1/3, "
    "the weight of two colour-singlet mesons\n"
    "  (Fierz), and as the range R of the meson-meson coordinate grows its rms "
    "size grows with R while its\n"
    "  energy above twice the meson of the same basis falls like 1/R² (about a "
    "factor 4 per doubling, to\n"
    "  +0.3 MeV for cc c̄c̄ and +0.1 MeV for bb b̄b̄ at R = 60 GeV⁻¹): the kinetic "
    "energy of two free mesons in a\n"
    "  box. The remaining gap to the model's threshold is the error of the "
    "meson inside the four-body\n"
    "  basis, and it shrinks with the larger basis. It is the lowest level of "
    "the discretised two-meson\n"
    "  continuum, not a bound state: the models bind no cc c̄c̄ or bb b̄b̄ "
    "state below threshold, in line\n"
    "  with lattice NRQCD for bb b̄b̄\n"
    "  (Hughes, Eichten, Davies, Phys. Rev. D 97, 054505 (2018)). Resonances "
    "above threshold (as the\n"
    "  structures in the J/ψ-pair spectrum) are not bound-state problems; the "
    "complex scaling of the engine\n"
    "  is validated but its basis is not yet large enough to resolve them (the "
    "notes, §complex scaling).\n";

Args operator+(Args a, const Args& b) {
  a.insert(a.end(), b.begin(), b.end());
  return a;
}

std::string shortest(double v) {
  char buf[64];
  const auto r = std::to_chars(buf, buf + sizeof buf, v);
  return std::string(buf, r.ptr);
}

std::string particles(const std::string& flavours) {
  std::string out;
  for (char c : flavours) out += (out.empty() ? "" : ",") + std::string(1, c);
  return out;
}

// the model and the fitted parameters of its c cbar and b bbar fits
Args model_args(const Value& run) {
  const Value& cfg = run.at("config");
  Args a{"--model",      cfg.at("model").str(),
         "--running",    cfg.at("running").str(),
         "--spin",       cfg.at("spin").str(),
         "--lambda",     shortest(cfg.number("lambda_qcd", 0.3)),
         "--gluon-mass", shortest(cfg.number("gluon_mass", 0.5))};
  for (const auto& s : run.at("systems").items()) {
    const std::string name = s.str("system", "");
    const std::string flavour = name == "ccbar"  ? "c"
                                : name == "bbar" ? "b"
                                                 : "";
    if (flavour.empty()) continue;
    std::map<std::string, double> theta;
    const auto values = numbers_of(s.at("theta"));
    const auto& names = s.at("theta_names").items();
    for (std::size_t i = 0; i < std::min(values.size(), names.size()); ++i)
      theta[names[i].str()] = values[i];
    std::string text = flavour + ":";
    bool first = true;
    for (const char* k : {"m1", "alpha_s", "b", "c", "sigma", "mu_s"}) {
      text += (first ? "" : ",") + shortest(theta.at(k));
      first = false;
    }
    a = a + Args{"--theta", text};
  }
  return a;
}

const Value& answer(const Value& results, const std::string& key) {
  const Value* v = results.find(key);
  if (!v) throw std::runtime_error("multiquark: no run " + key);
  return *v;
}
const Value& level(const Value& results, const std::string& key,
                   std::size_t i = 0) {
  return answer(results, key).at("levels").items().at(i);
}
double mass(const Value& results, const std::string& key, std::size_t i = 0) {
  return level(results, key, i).at("M_GeV").number();
}
double entry(const Value& level, const char* list, std::size_t i) {
  return level.at(list).items().at(i).number();
}

std::string flavoured(const char* name, const char* S) {
  return std::string(name) + " J=" + (std::string(S) == "1.5" ? "3/2" : "1/2");
}

bool mixed(const char* name) {
  return std::set<char>(name, name + 3).size() > 1;
}

std::function<std::string(const Value*)> mev(const char* format) {
  return [format](const Value* v) {
    return v ? num(format, 1e3 * v->number()) : std::string("–");
  };
}

void write_file(const std::string& path, const std::string& text) {
  std::ofstream f(path, std::ios::binary);
  f << text;
  if (!f) throw std::runtime_error("cannot write " + path);
}

Value read_json(const std::string& path) {
  const std::string text = slurp(path);
  if (text.empty()) throw std::runtime_error("cannot read " + path);
  return Value::parse(text);
}

// the answer of one `qs few` run
Value solve(const std::string& binary, const Args& args,
            const std::string& base) {
  const std::string out = base + ".out", err = base + ".err";
  std::vector<std::string> command{"few"};
  command.insert(command.end(), args.begin(), args.end());
  const int rc = execute(binary, command, out, err);
  const std::string text = slurp(out), message = slurp(err);
  fs::remove(out);
  fs::remove(err);
  if (rc != 0)
    throw std::runtime_error("qs few (" + std::to_string(rc) + "): " + base +
                             ": " + message);
  return Value::parse(text);
}

// runs the jobs, `parallel` at a time; `done` is called after each, serialised
void run_jobs(const std::vector<FewJob>& jobs, int parallel,
              const std::string& binary, const std::string& scratch,
              std::vector<Value>& answers,
              const std::function<void(std::size_t)>& done) {
  if (!fs::exists(binary))
    throw std::runtime_error("build first: " + binary + " not found");
  answers.assign(jobs.size(), Value());
  std::atomic<std::size_t> next{0};
  std::mutex mutex;
  std::exception_ptr failure;
  std::vector<std::thread> pool;
  for (int t = 0; t < std::max(1, parallel); ++t)
    pool.emplace_back([&] {
      for (std::size_t i = next++; i < jobs.size(); i = next++) {
        try {
          Value a =
              solve(binary, jobs[i].args, scratch + "/." + std::to_string(i));
          const std::lock_guard<std::mutex> lock(mutex);
          answers[i] = std::move(a);
          if (done) done(i);
        } catch (...) {
          const std::lock_guard<std::mutex> lock(mutex);
          if (!failure) failure = std::current_exception();
          next = jobs.size();
        }
      }
    });
  for (auto& t : pool) t.join();
  if (failure) std::rethrow_exception(failure);
}

}  // namespace

std::vector<FewJob> multiquark_jobs(const std::string& tag, const Value& run) {
  const Args model = model_args(run);
  const bool reference = tag == kMultiquarkReference;
  std::vector<FewJob> jobs;
  for (const std::string f : {"c", "b"})
    for (const std::string S : {"0", "1"})
      jobs.push_back(
          {"meson-" + f + f + "-S" + S,
           model + Args{"--particles", f + "," + f, "--S", S, "--levels", "2"} +
               kBasis2});
  for (const auto& b : kBaryons) {
    const std::string key = std::string(b.name) + "-S" + b.S;
    const Args base =
        model + Args{"--particles", particles(b.name), "--S", b.S};
    for (int rule = 0; rule < (mixed(b.name) ? 4 : 1); ++rule)
      jobs.push_back(
          {key + "-rule" + std::to_string(rule),
           base + Args{"--rule", std::to_string(rule), "--levels", "3"} +
               kBasis3});
    if (reference)
      jobs.push_back({key + "-big", base + Args{"--levels", "3"} + kBig3});
  }
  for (const char* name : kTetra)
    for (const std::string S : {"0", "1", "2"}) {
      const std::string key = std::string(name) + "-S" + S;
      const Args base =
          model +
          Args{"--particles", particles(name), "--S", S, "--levels", "4"};
      jobs.push_back({key, base + kBasis4});
      // the larger four-body basis takes minutes a run
      if (reference && S == "0") jobs.push_back({key + "-big", base + kBig4});
    }
  return jobs;
}

std::vector<FewJob> stabilisation_jobs(const Value& run) {
  const Args model = model_args(run);
  const Args base{"--basis", "6,0.08,6", "--random", "200"};
  std::vector<FewJob> jobs;
  for (const char* name : kTetra) {
    for (int R : kRange)
      if (R != 15)
        jobs.push_back({std::string(name) + "-S0-R" + std::to_string(R),
                        model +
                            Args{"--particles", particles(name), "--S", "0",
                                 "--levels", "4"} +
                            base + Args{"--rmax-cluster", std::to_string(R)}});
    // the meson in the geometric set of the four-body basis: the threshold
    // that basis can reach
    const std::string f(1, name[0]);
    jobs.push_back({"meson-" + f + f + "-S0-basis4",
                    model + Args{"--particles", f + "," + f, "--S", "0",
                                 "--levels", "1", "--basis", "6,0.08,6"}});
  }
  return jobs;
}

std::pair<Rows, Rows> multiquark_rows(const std::vector<Value>& runs) {
  Rows baryons, tetraquarks;
  for (const auto& run : runs) {
    const Value& r = run.at("results");
    std::map<std::string, double> meson;
    for (const std::string f : {"c", "b"})
      for (const std::string S : {"0", "1"})
        meson[f + S] = mass(r, "meson-" + f + f + "-S" + S);
    Value row = Value::object();
    row.set("tag", run.at("tag")).set("label", run.at("label"));
    for (const auto& b : kBaryons) {
      const std::string key = std::string(b.name) + "-S" + b.S;
      const double m0 = mass(r, key + "-rule0");
      row.set(key, m0);
      double spread = 0;
      for (const char* k : {"1", "2", "3"})
        if (r.find(key + "-rule" + k))
          spread = std::max(spread, std::fabs(mass(r, key + "-rule" + k) - m0));
      row.set(key + "_interp", spread);
      row.set(key + "_rms", entry(level(r, key + "-rule0"), "rms_fm", 0));
      if (r.find(key + "-big"))
        row.set(key + "_conv", std::fabs(mass(r, key + "-big") - m0));
    }
    baryons.push_back(std::move(row));
    for (const char* name : kTetra) {
      const std::string f(1, name[0]);
      for (int S = 0; S < 3; ++S) {
        // the lowest S-wave two-meson threshold: 0+0, 0+1, 1+1
        const double threshold = meson.at(f + (S == 2 ? "1" : "0")) +
                                 meson.at(f + (S == 0 ? "0" : "1"));
        const std::string key = std::string(name) + "-S" + std::to_string(S);
        const Value& e0 = level(r, key);
        Value t = Value::object();
        t.set("tag", run.at("tag")).set("label", run.at("label"));
        t.set("system", name).set("S", S).set("threshold", threshold);
        t.set("E0", mass(r, key)).set("binding", mass(r, key) - threshold);
        t.set("w_3bar3", entry(e0, "colour_weight", 0));
        t.set("rms12", entry(e0, "rms_fm", 0));
        t.set("rms13", entry(e0, "rms_fm", 1));
        t.set("E1", answer(r, key).at("levels").items().size() > 1
                        ? mass(r, key, 1)
                        : kNaN);
        if (r.find(key + "-big")) t.set("E0_big", mass(r, key + "-big"));
        tetraquarks.push_back(std::move(t));
      }
    }
  }
  return {std::move(baryons), std::move(tetraquarks)};
}

Rows stabilisation_rows(const Value& stabilisation, const Rows& tetraquarks) {
  const Value& r = stabilisation.at("results");
  Rows out;
  for (const char* name : kTetra) {
    double threshold = kNaN;
    for (const auto& t : tetraquarks)
      if (t.str("tag", "") == kMultiquarkReference &&
          t.str("system", "") == name && cell_number(t, "S") == 0)
        threshold = cell_number(t, "threshold");
    const std::string f(1, name[0]);
    const double basis4 = 2 * mass(r, "meson-" + f + f + "-S0-basis4");
    for (int R : kRange) {
      const std::string key = std::string(name) + "-S0-R" + std::to_string(R);
      const Value& e0 = level(r, key);
      const double E0 = mass(r, key), E1 = mass(r, key, 1);
      Value row = Value::object();
      row.set("system", name).set("R_GeVinv", R).set("threshold", threshold);
      row.set("threshold_basis4", basis4).set("E0", E0).set("E1", E1);
      row.set("d0", E0 - threshold).set("d1", E1 - threshold);
      row.set("d0_basis4", E0 - basis4);
      row.set("w_3bar3", entry(e0, "colour_weight", 0));
      row.set("rms13", entry(e0, "rms_fm", 1));
      out.push_back(std::move(row));
    }
  }
  return out;
}

std::string multiquark_markdown(const Rows& baryons, const Rows& tetraquarks,
                                const Rows& stabilisation) {
  std::vector<Column> all{{"label", "model", ""}},
      interp{{"label", "model", ""}};
  for (const auto& b : kBaryons) {
    const std::string key = std::string(b.name) + "-S" + b.S;
    all.push_back({key, flavoured(b.name, b.S), ".4f"});
    if (mixed(b.name))
      interp.push_back(
          {key + "_interp", flavoured(b.name, b.S), "", mev("%.1f")});
  }
  std::string md =
      "# Baryons and all-heavy tetraquarks of Models A and B\n\n"
      "Generated by `qs multiquark`. Every number is a prediction from the "
      "parameters of the meson fits of the same configuration (main sweep); no "
      "parameter is fitted to a baryon or a tetraquark. Masses in GeV; "
      "derivations in the multiquark notes (v1.4.0: "
      "docs/notes/multiquark_gem_notes.pdf).\n\n"
      "## Baryons (ground states)\n\n" +
      md_table(baryons, all) +
      "\nInterpolation systematic of the mixed-flavour pairs (largest shift "
      "under rules 1–3, MeV):\n\n" +
      md_table(baryons, interp) +
      "\n## All-heavy tetraquarks: lowest level against the model's own "
      "threshold\n\n";
  std::vector<Column> t = columns(
      {"label", "system", "S", "threshold", "E0", "binding", "w_3bar3", "rms13",
       "E1"},
      {"model", "system", "S", "threshold", "lowest level",
       "lowest − threshold (MeV)", "weight 3̄3", "rms r_13 (fm)", "next level"},
      {"", "", "d", ".4f", ".4f", "", ".3f", ".2f", ".4f"});
  t[5].custom = mev("%.1f");
  md +=
      md_table(tetraquarks, t) +
      "\n## Baryons against lattice QCD\n\n"
      "Lattice: Brown, Detmold, Meinel, Orginos, Phys. Rev. D 90, 094507 "
      "(2014), Table XVIII (continuum limit, physical pion mass). The "
      "difference is the ensemble median minus the lattice value; the lattice "
      "error is its statistical and systematic errors in quadrature.\n\n";
  Rows lattice;
  for (const auto& b : kBaryons) {
    const std::string key = std::string(b.name) + "-S" + b.S;
    std::vector<double> v;
    for (const auto& r : baryons) v.push_back(1e3 * cell_number(r, key));
    if (v.empty()) throw std::runtime_error("multiquark: no baryon rows");
    std::sort(v.begin(), v.end());
    const double middle = v[v.size() / 2];
    const auto& [value, stat, syst] = kLattice.at(key);
    Value row = Value::object();
    row.set("key", flavoured(b.name, b.S));
    row.set("lat", std::to_string(value) + "(" + std::to_string(stat) + ")(" +
                       std::to_string(syst) + ")");
    row.set("med", middle).set("lo", v.front()).set("hi", v.back());
    row.set("d", middle - value);
    row.set("err", std::hypot(static_cast<double>(stat), syst));
    lattice.push_back(std::move(row));
  }
  md += md_table(
      lattice,
      columns({"key", "lat", "med", "lo", "hi", "d", "err"},
              {"baryon", "lattice (MeV)", "median, 15 models", "lowest",
               "highest", "median − lattice", "lattice error"},
              {"", "", ".0f", ".0f", ".0f", "+.0f", ".0f"}));
  if (!stabilisation.empty()) {
    md +=
        "\n## Is the lowest tetraquark level a bound state? Stabilisation\n\n"
        "Representative model, S = 0, standard basis with the range of the "
        "meson-meson coordinate stretched. A bound state stays where it is; "
        "the "
        "levels of a discretised two-meson continuum fall as the range grows, "
        "the lowest towards two free mesons as well as the basis describes "
        "them. That limit is not the threshold of the 30-function meson solver "
        "but twice the meson computed in the geometric set of the four-body "
        "basis (6 functions, 0.08–6 GeV⁻¹): the last column.\n\n";
    std::vector<Column> c = columns(
        {"system", "R_GeVinv", "E0", "d0", "d1", "w_3bar3", "rms13",
         "d0_basis4"},
        {"system", "range R (GeV⁻¹)", "lowest level",
         "lowest − threshold (MeV)", "next − threshold (MeV)", "weight 3̄3",
         "rms r_13 (fm)", "lowest − threshold in the same basis (MeV)"},
        {"", "d", ".4f", "", "", ".3f", ".2f", ""});
    c[3].custom = c[4].custom = c[7].custom = mev("%+.1f");
    md += md_table(stabilisation, c);
  }
  return md + "\n## Reading\n\n" + kReading;
}

// ---- AL1

namespace {

const std::array<std::pair<const char*, const char*>, 6> kMesons{
    {{"c", "c"}, {"b", "b"}, {"c", "u"}, {"b", "u"}, {"b", "c"}, {"u", "u"}}};
const std::array<std::pair<const char*, const char*>, 6> kLightBaryons{
    {{"c,c,u", "0.5"},
     {"c,c,u", "1.5"},
     {"b,b,u", "0.5"},
     {"b,b,u", "1.5"},
     {"b,c,u", "0.5"},
     {"b,c,u", "1.5"}}};

// a meson "q qbar" of total spin S
struct Meson {
  const char* q;
  const char* qbar;
  int S;
};
struct Four {
  const char* name;
  const char* particles;
  const char* anti;
  int S;
  const char* isospin0;  // the isospin-0 pair, or empty
  // every S-wave two-meson threshold of this spin; for hidden charm the last
  // is D Dbar(*)
  std::vector<std::pair<Meson, Meson>> thresholds;
};
const std::vector<Four>& four_body() {
  static const std::vector<Four> list{
      {"T_cc",
       "c,c,u,d",
       "0,0,1,1",
       1,
       "2,3",
       {{{"c", "u", 0}, {"c", "u", 1}}, {{"c", "u", 1}, {"c", "u", 1}}}},
      {"T_bb",
       "b,b,u,d",
       "0,0,1,1",
       1,
       "2,3",
       {{{"b", "u", 0}, {"b", "u", 1}}, {{"b", "u", 1}, {"b", "u", 1}}}},
      {"T_bc",
       "b,c,u,d",
       "0,0,1,1",
       0,
       "2,3",
       {{{"b", "u", 0}, {"c", "u", 0}}, {{"b", "u", 1}, {"c", "u", 1}}}},
      {"T_bc",
       "b,c,u,d",
       "0,0,1,1",
       1,
       "2,3",
       {{{"b", "u", 0}, {"c", "u", 1}}, {{"b", "u", 1}, {"c", "u", 0}}}},
      {"ccbar u ubar",
       "c,c,u,u",
       "0,1,0,1",
       0,
       "",
       {{{"c", "c", 0}, {"u", "u", 0}},
        {{"c", "c", 1}, {"u", "u", 1}},
        {{"c", "u", 0}, {"c", "u", 0}}}},
      {"ccbar u ubar",
       "c,c,u,u",
       "0,1,0,1",
       1,
       "",
       {{{"c", "c", 1}, {"u", "u", 0}},
        {{"c", "c", 0}, {"u", "u", 1}},
        {{"c", "u", 0}, {"c", "u", 1}}}},
      {"ccbar u ubar",
       "c,c,u,u",
       "0,1,0,1",
       2,
       "",
       {{{"c", "c", 1}, {"u", "u", 1}}, {{"c", "u", 1}, {"c", "u", 1}}}}};
  return list;
}
const std::array<std::pair<const char*, Args>, 2>& al1_sizes() {
  static const std::array<std::pair<const char*, Args>, 2> sizes{
      {{"small",
        {"--basis", "6,0.05,6", "--rmax-cluster", "12", "--random", "200",
         "--mass-scale", "1"}},
       {"large",
        {"--basis", "6,0.05,6", "--rmax-cluster", "20", "--random", "600",
         "--mass-scale", "1"}}}};
  return sizes;
}

std::string meson_key(const std::string& q, const std::string& qbar, int S) {
  return "meson " + q + qbar + " S" + std::to_string(S);
}
std::string four_key(const Four& f, const char* size) {
  return std::string(f.name) + " S" + std::to_string(f.S) + " " + size;
}

}  // namespace

std::vector<FewJob> al1_jobs() {
  const Args al1{"--potential", "al1"};
  std::vector<FewJob> jobs;
  for (const auto& [q, qbar] : kMesons)
    for (int S = 0; S < 2; ++S)
      jobs.push_back({meson_key(q, qbar, S),
                      al1 + Args{"--particles", std::string(q) + "," + qbar,
                                 "--S", std::to_string(S), "--levels", "1",
                                 "--basis", "40,0.01,30"}});
  for (const auto& [p, S] : kLightBaryons)
    jobs.push_back(
        {std::string("baryon ") + p + " S" + S,
         al1 + Args{"--particles", p, "--S", S, "--levels", "2", "--basis",
                    "12,0.05,8", "--random", "400", "--mass-scale", "1"}});
  for (const auto& f : four_body())
    for (const auto& [size, basis] : al1_sizes()) {
      Args a =
          al1 + Args{"--particles", f.particles,         "--anti",   f.anti,
                     "--S",         std::to_string(f.S), "--levels", "4"};
      if (*f.isospin0) a = a + Args{"--isospin0", f.isospin0};
      jobs.push_back({four_key(f, size), a + basis});
    }
  return jobs;
}

Rows al1_rows(const Value& results) {
  const auto meson = [&](const Meson& m) {
    return mass(results, meson_key(m.q, m.qbar, m.S));
  };
  Rows out;
  for (const auto& f : four_body()) {
    double threshold = std::numeric_limits<double>::infinity();
    for (const auto& [a, b] : f.thresholds)
      threshold = std::min(threshold, meson(a) + meson(b));
    const bool hidden = std::string(f.name).starts_with("ccbar");
    const double dd = hidden ? meson(f.thresholds.back().first) +
                                   meson(f.thresholds.back().second)
                             : kNaN;
    for (const auto& [size, basis] : al1_sizes()) {
      const std::string key = four_key(f, size);
      const auto& levels = answer(results, key).at("levels").items();
      const Value& e0 = levels.at(0);
      Value row = Value::object();
      row.set("system", f.name).set("S", f.S).set("basis", size);
      row.set("threshold", threshold).set("D_threshold", dd);
      row.set("E0", e0.at("M_GeV")).set("E3", levels.back().at("M_GeV"));
      row.set("binding", e0.at("M_GeV").number() - threshold);
      row.set("w0", entry(e0, "colour_weight", 0));
      row.set("rms_hh", entry(e0, "rms_fm", 0));
      row.set("rms_ll", entry(e0, "rms_fm", 5));
      row.set("kept", answer(results, key).at("kept"));
      out.push_back(std::move(row));
    }
  }
  return out;
}

std::string al1_markdown(const Value& results, const Rows& rows) {
  Rows mesons, baryons;
  for (const auto& [q, qbar] : kMesons) {
    Value r = Value::object();
    r.set("m", std::string(q) + qbar);
    r.set("S0", mass(results, meson_key(q, qbar, 0)));
    r.set("S1", mass(results, meson_key(q, qbar, 1)));
    mesons.push_back(std::move(r));
  }
  for (const auto& [p, S] : kLightBaryons) {
    Value r = Value::object();
    r.set("system", p).set("S", std::stod(S));
    r.set("M", mass(results, std::string("baryon ") + p + " S" + S));
    baryons.push_back(std::move(r));
  }
  std::vector<Column> c = columns(
      {"system", "S", "basis", "kept", "threshold", "E0", "binding", "w0",
       "rms_hh", "rms_ll"},
      {"system", "S", "basis", "functions", "lowest threshold", "lowest level",
       "lowest − threshold (MeV)", "weight of the first colour state",
       "rms heavy pair (fm)", "rms light pair (fm)"},
      {"", "d", "", "d", ".4f", ".4f", "", ".3f", ".2f", ".2f"});
  c[6].custom = mev("%.1f");
  std::string dd;
  for (const auto& r : rows)
    if (r.str("system", "").starts_with("ccbar") &&
        r.str("basis", "") == "small")
      dd += (dd.empty() ? "" : ", ") + std::string("S = ") +
            num("%.0f", cell_number(r, "S")) + ": " +
            num("%.4f", cell_number(r, "D_threshold"));
  return "# Systems with light quarks in the AL1 potential\n\n"
         "Generated by `qs al1` (`qs few --potential al1`). AL1: Semay and "
         "Silvestre-Brac, Z. Phys. C 61, 271 (1994), a global fit to the "
         "masses of light and heavy mesons. The quarkonium fits of this "
         "repository fix no "
         "light-quark parameter, so these systems use AL1 throughout. Masses "
         "in "
         "GeV.\n\n## AL1 mesons (same engine)\n\n" +
         md_table(mesons, columns({"m", "S0", "S1"}, {"q q̄′", "S = 0", "S = 1"},
                                  {"", ".4f", ".4f"})) +
         "\n## Doubly heavy baryons\n\n" +
         md_table(baryons,
                  columns({"system", "S", "M"}, {"system", "S", "mass"},
                          {"", ".1f", ".4f"})) +
         "\n## Four-body systems against the AL1 thresholds\n\n" +
         md_table(rows, c) +
         "\nFor c c̄ u ū the lowest thresholds are a charmonium and a light "
         "meson; the D D̄(*) threshold is higher: " +
         dd +
         " GeV. For S = 1, the quantum numbers of the X(3872), the four levels "
         "stay below it, so this table says nothing about such a state; that "
         "needs many levels with stabilisation or "
         "complex scaling (notes, sec. 8).\n"
         "\nThe first colour state is |3̄₁₂3₃₄⟩ for QQ q̄q̄ and |1₁₂1₃₄⟩ for "
         "c c̄ u ū. Every level is a variational upper bound and the thresholds "
         "are converged to well below 1 MeV, so a negative difference is a "
         "lower bound on the binding: in AL1, T_bb, T_cc and both T_bc are "
         "bound. The larger basis is the convergence check; T_bb is converged "
         "to about 1 MeV, T_cc and T_bc are not (5 MeV between the bases; the "
         "stochastic selection of `qs few --select` lowers them further). "
         "Published AL1 values (arXiv:1910.13394): T_bb 10.493 GeV, 151 MeV "
         "below B̄B̄*; T_cc 3.865 GeV, 13 MeV below DD*.\n";
}

// ---- the tables of the notes

namespace {

const std::array<std::pair<const char*, const char*>, 6> kTexBaryons{
    {{"ccc-S1.5", R"($\Omega_{ccc}$ ($\frac32^+$))"},
     {"bbb-S1.5", R"($\Omega_{bbb}$ ($\frac32^+$))"},
     {"ccb-S0.5", R"($\Omega_{ccb}$ ($\frac12^+$))"},
     {"ccb-S1.5", R"($\Omega_{ccb}$ ($\frac32^+$))"},
     {"bbc-S0.5", R"($\Omega_{bbc}$ ($\frac12^+$))"},
     {"bbc-S1.5", R"($\Omega_{bbc}$ ($\frac32^+$))"}}};

std::string field(const Value& row, const std::string& key) {
  return row.str(key, "");
}
double value_of(const Value& row, const std::string& key) {
  const std::string s = field(row, key);
  if (s.empty()) throw std::runtime_error("multiquark tables: no " + key);
  return std::stod(s);
}
std::string tex_line(const Args& cells) {
  std::string s;
  for (std::size_t i = 0; i < cells.size(); ++i)
    s += (i ? " & " : "") + cells[i];
  return s + R"( \\)" + "\n";
}
std::string range_text(const std::vector<double>& v, const char* format) {
  const auto [lo, hi] = std::minmax_element(v.begin(), v.end());
  return num(format, *lo) + "--" + num(format, *hi);
}
// the tables are written with one trailing newline, also when empty
std::string table_text(const std::string& lines) {
  return lines.empty() ? "\n" : lines;
}

std::map<std::string, std::string> baryon_tables(const Rows& b) {
  if (b.empty()) throw std::runtime_error("multiquark tables: no baryons");
  std::string summary, models, lattice;
  for (const auto& [key, name] : kTexBaryons) {
    const std::string k = key;
    std::vector<double> v, interp, conv;
    for (const auto& r : b) {
      v.push_back(value_of(r, k));
      if (!field(r, k + "_interp").empty())
        interp.push_back(value_of(r, k + "_interp"));
      if (!field(r, k + "_conv").empty())
        conv.push_back(value_of(r, k + "_conv"));
    }
    std::string shift = "--", converged = "--";
    if (std::any_of(interp.begin(), interp.end(),
                    [](double x) { return x != 0; }))
      shift =
          num("%.0f", 1e3 * *std::max_element(interp.begin(), interp.end()));
    if (!conv.empty()) {
      const double worst = *std::max_element(conv.begin(), conv.end());
      converged = worst >= 5e-6 ? num("%.2f", 1e3 * worst) : "$<0.01$";
    }
    summary += tex_line({name, num("%.3f", median(v)), range_text(v, "%.3f"),
                         shift, converged});
    std::vector<double> m;
    for (double x : v) m.push_back(1e3 * x);
    const auto& [value, stat, syst] = kLattice.at(k);
    const double middle = median(m);
    lattice +=
        tex_line({name,
                  "$" + std::to_string(value) + "(" + std::to_string(stat) +
                      ")(" + std::to_string(syst) + ")$",
                  num("%.0f", middle), range_text(m, "%.0f"),
                  "$" + num("%+.0f", middle - value) + "$",
                  num("%.0f", std::hypot(static_cast<double>(stat), syst))});
  }
  for (const auto& r : b) {
    std::string label = field(r, "label");
    std::replace(label.begin(), label.end(), ' ', '~');
    models += tex_line({label, num("%.4f", value_of(r, "ccc-S1.5")),
                        num("%.4f", value_of(r, "bbb-S1.5")),
                        num("%.4f", value_of(r, "ccb-S0.5")),
                        num("%.4f", value_of(r, "bbc-S0.5"))});
  }
  return {{"mq_baryons.tex", summary},
          {"mq_baryons_models.tex", models},
          {"mq_lattice.tex", lattice}};
}

std::string tetra_symbol(const std::string& system) {
  return system == "cccc" ? R"($cc\bar c\bar c$)" : R"($bb\bar b\bar b$)";
}

std::string tetraquark_table(const Rows& t) {
  std::string out;
  for (const std::string system : {"cccc", "bbbb"})
    for (const std::string S : {"0", "1", "2"}) {
      std::vector<double> d, w, big;
      for (const auto& r : t) {
        if (field(r, "system") != system || field(r, "S") != S) continue;
        d.push_back(1e3 * value_of(r, "binding"));
        w.push_back(value_of(r, "w_3bar3"));
        if (!field(r, "E0_big").empty())
          big.push_back(1e3 *
                        (value_of(r, "E0_big") - value_of(r, "threshold")));
      }
      if (d.empty())
        throw std::runtime_error("multiquark tables: no " + system);
      const auto [dlo, dhi] = std::minmax_element(d.begin(), d.end());
      const auto [wlo, whi] = std::minmax_element(w.begin(), w.end());
      const std::string lo = num("%.3f", *wlo), hi = num("%.3f", *whi);
      out += tex_line(
          {tetra_symbol(system), S,
           "$" + num("%+.1f", *dlo) + "$ to $" + num("%+.1f", *dhi) + "$",
           big.empty() ? "--" : "$" + num("%+.1f", big[0]) + "$",
           lo == hi ? lo : lo + "--" + hi});
    }
  return out;
}

std::string stabilisation_table(const Rows& rows) {
  std::string out;
  const auto shift = [](const Value& r, const char* key) {
    return "$" + num("%+.1f", 1e3 * value_of(r, key)) + "$";
  };
  for (const auto& r : rows)
    out += tex_line({tetra_symbol(field(r, "system")), field(r, "R_GeVinv"),
                     num("%.4f", value_of(r, "E0")), shift(r, "d0"),
                     shift(r, "d1"), num("%.3f", value_of(r, "w_3bar3")),
                     num("%.2f", value_of(r, "rms13")), shift(r, "d0_basis4")});
  return out;
}

std::string al1_table(const Rows& rows) {
  std::string out;
  for (const auto& r : rows) {
    const std::string system = field(r, "system");
    const std::string name = system == "T_cc"   ? "$T_{cc}$"
                             : system == "T_bb" ? "$T_{bb}$"
                             : system == "T_bc" ? "$T_{bc}$"
                                                : R"($c\bar cu\bar u$)";
    out += tex_line({name, field(r, "S"), field(r, "basis"), field(r, "kept"),
                     num("%.4f", value_of(r, "threshold")),
                     num("%.4f", value_of(r, "E0")),
                     "$" + num("%+.1f", 1e3 * value_of(r, "binding")) + "$"});
  }
  return out;
}

}  // namespace

std::vector<std::string> write_notes_tex(const std::string& out) {
  std::map<std::string, std::string> files;
  const auto source = [&](const char* name) {
    return out + "/data/" + name + ".csv";
  };
  if (fs::exists(source("multiquark_baryons")))
    files = baryon_tables(read_csv(source("multiquark_baryons")));
  if (fs::exists(source("multiquark_tetraquarks"))) {
    files["mq_tetraquarks.tex"] =
        tetraquark_table(read_csv(source("multiquark_tetraquarks")));
    files["mq_stab.tex"] =
        fs::exists(source("multiquark_stabilisation"))
            ? stabilisation_table(read_csv(source("multiquark_stabilisation")))
            : "";
  }
  if (fs::exists(source("al1_four_body")))
    files["mq_al1.tex"] = al1_table(read_csv(source("al1_four_body")));
  std::vector<std::string> written;
  if (!files.empty()) fs::create_directories(out + "/tex");
  for (const auto& [name, lines] : files) {
    write_file(out + "/tex/" + name, table_text(lines));
    written.push_back(name);
  }
  return written;
}

// ---- the runs

void run_multiquark(const FewOptions& opt) {
  const Records main = load_records(opt.results + "/main");
  const std::regex match(opt.only);
  Tags tags;
  for (const auto& t : physical_set(main))
    if ((t[0] == 'A' || t[0] == 'B') &&
        (opt.only.empty() || std::regex_search(t, match)))
      tags.push_back(t);
  if (tags.empty()) throw std::runtime_error("multiquark: no configuration");
  // the representative model first
  std::stable_sort(
      tags.begin(), tags.end(), [](const std::string& a, const std::string& b) {
        return (a == kMultiquarkReference) > (b == kMultiquarkReference);
      });
  const std::string dir = opt.results + "/multiquark";
  fs::create_directories(dir);
  std::vector<Value> runs;
  for (const auto& tag : tags) {
    const std::string path = dir + "/" + tag + ".json";
    if (fs::exists(path)) {
      runs.push_back(read_json(path));
      continue;
    }
    const auto jobs = multiquark_jobs(tag, need_run(main, tag));
    std::vector<Value> answers;
    run_jobs(jobs, opt.jobs, opt.qs, dir, answers, {});
    Value results = Value::object();
    for (std::size_t i = 0; i < jobs.size(); ++i)
      results.set(jobs[i].key, std::move(answers[i]));
    Value run = Value::object();
    run.set("tag", tag).set("label", label_of(tag));
    run.set("results", std::move(results));
    write_file(path, run.dump() + "\n");
    std::cout << "multiquark " << tag << ": " << jobs.size() << " runs"
              << std::endl;
    runs.push_back(std::move(run));
  }
  const auto [baryons, tetraquarks] = multiquark_rows(runs);
  Rows stabilisation;
  if (tags.front() == kMultiquarkReference) {
    const std::string path = dir + "/stabilisation.json";
    Value stored = Value::object();
    if (fs::exists(path)) stored = read_json(path).at("results");
    std::vector<FewJob> todo;
    for (auto& j : stabilisation_jobs(need_run(main, kMultiquarkReference)))
      if (!stored.find(j.key)) todo.push_back(std::move(j));
    std::vector<Value> answers;
    if (!todo.empty()) run_jobs(todo, opt.jobs, opt.qs, dir, answers, {});
    for (std::size_t i = 0; i < todo.size(); ++i)
      stored.set(todo[i].key, std::move(answers[i]));
    for (const char* name : kTetra)
      stored.set(std::string(name) + "-S0-R15",
                 answer(runs.front().at("results"), std::string(name) + "-S0"));
    Value ranges = Value::list(kRange);
    Value all = Value::object();
    all.set("tag", kMultiquarkReference).set("R_GeVinv", std::move(ranges));
    all.set("results", std::move(stored));
    write_file(path, all.dump() + "\n");
    stabilisation = stabilisation_rows(all, tetraquarks);
  }
  fs::create_directories(opt.out + "/data");
  write_file(opt.out + "/data/multiquark_baryons.csv", to_csv(baryons, 9));
  write_file(opt.out + "/data/multiquark_tetraquarks.csv",
             to_csv(tetraquarks, 9));
  if (!stabilisation.empty())
    write_file(opt.out + "/data/multiquark_stabilisation.csv",
               to_csv(stabilisation, 9));
  write_file(opt.out + "/multiquark.md",
             multiquark_markdown(baryons, tetraquarks, stabilisation));
  write_notes_tex(opt.out);
}

void run_al1(const FewOptions& opt) {
  const std::string dir = opt.results + "/al1", path = dir + "/al1.json";
  fs::create_directories(dir);
  Value results = fs::exists(path) ? read_json(path) : Value::object();
  std::vector<FewJob> todo;
  for (auto& j : al1_jobs())
    if (!results.find(j.key)) todo.push_back(std::move(j));
  std::vector<Value> answers;
  if (!todo.empty())
    run_jobs(todo, opt.jobs, opt.qs, dir, answers, [&](std::size_t i) {
      results.set(todo[i].key, answers[i]);
      write_file(path, results.dump() + "\n");
      std::cout << "al1 " << todo[i].key << " "
                << num("%.4f", mass(results, todo[i].key)) << std::endl;
    });
  const Rows rows = al1_rows(results);
  fs::create_directories(opt.out + "/data");
  write_file(opt.out + "/data/al1_four_body.csv", to_csv(rows, 9));
  write_file(opt.out + "/al1.md", al1_markdown(results, rows));
  write_notes_tex(opt.out);
}

}  // namespace qgem::analysis
