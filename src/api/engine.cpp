#include "api/engine.hpp"

#include <unistd.h>

#include <atomic>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <sstream>
#include <stdexcept>

#include "analysis/records.hpp"
#include "analysis/selection.hpp"
#include "api/model.hpp"
#include "core/constants.hpp"
#include "few/select.hpp"
#include "few/standard.hpp"
#include "models/cache.hpp"
#include "report/run.hpp"
#include "solve/spectrum.hpp"

#ifndef QGEM_VERSION
#define QGEM_VERSION "unknown"
#endif

namespace qgem::api {

const char* version() { return QGEM_VERSION; }

namespace {

void only_keys(const Value& v, std::initializer_list<const char*> keys,
               const std::string& where) {
  for (const auto& [k, x] : v.members()) {
    bool ok = false;
    for (const char* a : keys) ok = ok || k == a;
    if (!ok) throw std::invalid_argument(where + ": unknown key \"" + k + "\"");
  }
}

struct Particle {
  char flavour;
  bool anti;
};
// "c", "c~" or "cbar"
Particle particle(const std::string& s) {
  if (s.empty() || std::string("udscb").find(s[0]) == std::string::npos ||
      (s.size() > 1 && s.substr(1) != "~" && s.substr(1) != "bar"))
    throw std::invalid_argument("particle \"" + s +
                                "\": u, d, s, c, b, with ~ for an antiquark");
  return {s[0], s.size() > 1};
}

std::vector<Particle> particles(const Value& req) {
  std::vector<Particle> out;
  for (const auto& x : req.at("particles").items())
    out.push_back(particle(x.str()));
  return out;
}

BasisSpec basis_of(const Value& req, BasisSpec b) {
  if (const Value* v = req.find("basis")) {
    only_keys(*v, {"n", "r1", "rmax", "eta"}, "basis");
    b.n = v->integer("n", b.n);
    b.r1 = v->number("r1", b.r1);
    b.rmax = v->number("rmax", b.rmax);
    b.eta = v->number("eta", b.eta);
  }
  if (b.n < 2 || b.n > 400 || !(b.r1 > 0) || !(b.rmax > b.r1) || !(b.eta > 0))
    throw std::invalid_argument("basis: 2 <= n <= 400, 0 < r1 < rmax, eta > 0");
  return b;
}

Value spectrum(const Value& req) {
  only_keys(req, {"task", "model", "particles", "L_max", "levels", "basis"},
            "spectrum");
  const auto q = particles(req);
  if (q.size() != 2 || q[0].anti || !q[1].anti)
    throw std::invalid_argument("spectrum: particles [quark, antiquark]");
  const SystemModel sm = SystemModel::from(req.at("model"));
  const Meson meson = sm.meson(q[0].flavour, q[1].flavour);
  const int Lmax = req.integer("L_max", 2), levels = req.integer("levels", 3);
  if (levels < 1) throw std::invalid_argument("spectrum: levels >= 1");
  const bool published = meson.theta.size() == 0;
  const BasisSpec spec =
      basis_of(req, published ? BasisSpec{.n = 40, .r1 = 0.02, .rmax = 40.0}
                              : BasisSpec{.n = 37, .r1 = 0.05, .rmax = 15.0});
  MatrixCache cache(spec);
  Value states = Value::array();
  for (const Channel& ch : meson.model->channels(Lmax, meson.equal_masses)) {
    const SolvedChannel sc =
        solve_channel(*meson.model, ch, meson.theta, cache);
    const int n = std::min<int>(levels, static_cast<int>(sc.levels.size()));
    for (int k = 0; k < n; ++k) {
      const Level& lv = sc.levels[k];
      double r2 = 0;
      int off = 0;
      for (std::size_t c = 0; c < sc.mats.L.size(); ++c) {
        const int L = sc.mats.L[c], size = sc.mats.block_size[c];
        const Vec v = lv.c.segment(off, size);
        r2 += v.dot(cache.r_power(L, L, 2) * v);
        off += size;
      }
      Value s = Value::object();
      s.set("state", ch.label())
          .set("n", k)
          .set("L", ch.comps[0].L)
          .set("S", ch.comps[0].S)
          .set("J", ch.J)
          .set("P", ch.P)
          .set("C", ch.C)
          .set("mass_GeV", lv.M)
          .set("rms_fm", std::sqrt(r2) * hbarc_GeV_fm)
          .set("weights", Value::list(lv.prob));
      states.push(std::move(s));
    }
  }
  Value out = Value::object();
  out.set("states", std::move(states))
      .set("jm_degenerate", published);  // no spin-orbit or tensor terms
  return out;
}

Value system(const Value& req) {
  only_keys(
      req,
      {"task", "model", "particles", "S", "isospin0", "basis", "rmax_cluster",
       "random", "seed", "mass_scale", "csm_theta", "levels", "select",
       "select_pool", "select_take", "select_range", "select_seed"},
      "system");
  const auto q = particles(req);
  const SystemModel sm = SystemModel::from(req.at("model"));
  few::StandardSpec s;
  for (const auto& p : q) {
    s.flavour.push_back(p.flavour);
    s.anti.push_back(p.anti);
    s.m.push_back(sm.mass(p.flavour));
  }
  s.S = req.at("S").number();
  if (const Value* iso = req.find("isospin0"))
    for (const auto& pr : iso->items()) {
      if (pr.items().size() != 2)
        throw std::invalid_argument("isospin0: pairs [i, j]");
      s.isospin0.emplace_back(pr.items()[0].integer(), pr.items()[1].integer());
    }
  const BasisSpec b =
      basis_of(req, BasisSpec{.n = 10, .r1 = 0.05, .rmax = 8.0, .eta = 1e-11});
  if (q.size() > 2 && b.n > 40)
    throw std::invalid_argument("system: basis.n <= 40 for N > 2");
  s.n = b.n, s.r1 = b.r1, s.rmax = b.rmax;
  s.rmax_cluster = req.number("rmax_cluster", -1.0);
  s.random = req.integer("random", 0);
  s.seed = static_cast<unsigned long>(req.number("seed", 20261202.0));
  s.mass_scale = req.number("mass_scale", 0.0);
  s.csm_theta = req.number("csm_theta", 0.0);
  few::FewBodyProblem p = few::standard_problem(s, sm.pairs(s.flavour));
  p.eta = b.eta;
  const int levels = req.integer("levels", 4);
  few::SelectionSpec sel;
  sel.n_add = req.integer("select", 0);
  sel.pool = req.integer("select_pool", sel.pool);
  sel.take = req.integer("select_take", sel.take);
  sel.seed = static_cast<unsigned long>(
      req.number("select_seed", static_cast<double>(sel.seed)));
  if (const Value* range = req.find("select_range")) {
    if (range->items().size() != 2)
      throw std::invalid_argument("system: select_range [r1, rmax]");
    sel.r1 = range->items()[0].number(), sel.rmax = range->items()[1].number();
  }
  few::Selection chosen;
  if (sel.n_add != 0) {
    chosen = few::select_functions(p, sel);
    p.extra.insert(p.extra.end(), chosen.functions.begin(),
                   chosen.functions.end());
  }
  const few::FewBodyResult r = few::solve(p, levels);

  Value lv = Value::array();
  for (const auto& l : r.levels) {
    std::vector<double> fm;
    for (double x : l.rms) fm.push_back(x * hbarc_GeV_fm);
    Value o = Value::object();
    o.set("mass_GeV", l.E)
        .set("colour_weight", Value::list(l.colour_weight))
        .set("rms_fm", Value::list(fm));
    lv.push(std::move(o));
  }
  Value pairs = Value::array();
  for (const auto& [i, j] : r.rms_pairs) pairs.push(Value(Value::Array{i, j}));
  Value out = Value::object();
  out.set("dim", r.dim)
      .set("kept", r.n_kept)
      .set("n_spatial", r.n_spatial)
      .set("threshold_masses_GeV", p.offset)
      .set("colour_labels", Value::list(r.colour_labels))
      .set("rms_pairs", std::move(pairs))
      .set("levels", std::move(lv));
  if (!chosen.history.empty()) {
    Value h = Value::array();
    for (const auto& x : chosen.history)
      h.push(Value(Value::Array{x.n_spatial, x.E}));
    out.set("selection", std::move(h));
  }
  if (s.csm_theta > 0) {
    Value e = Value::array();
    for (const auto& z : r.csm_E)
      e.push(Value(Value::Array{z.real(), z.imag()}));
    out.set("csm_E_GeV", std::move(e));
  }
  return out;
}

double radial_value(const few::RadialTerm& t, double r) {
  using few::RadialKind;
  switch (t.kind) {
    case RadialKind::Power:
      return std::pow(r, t.p);
    case RadialKind::Coulomb:
      return 1 / r;
    case RadialKind::ErfOverR:
      return std::erf(t.p * r) / r;
    case RadialKind::Gauss:
      return std::exp(-t.p * r * r);
    case RadialKind::Exp:
      return std::exp(-t.p * r);
    case RadialKind::Const:
      return 1.0;
    case RadialKind::Yukawa:
      return std::exp(-t.p * r) / r;
    case RadialKind::GaussExp:
      return std::exp(-t.p * r * r - t.q * r);
  }
  throw std::logic_error("radial_value: unknown kind");
}

Value potential(const Value& req) {
  only_keys(req, {"task", "model", "particles", "r"}, "potential");
  const auto q = particles(req);
  if (q.size() != 2 || q[0].anti || !q[1].anti)
    throw std::invalid_argument("potential: particles [quark, antiquark]");
  const SystemModel sm = SystemModel::from(req.at("model"));
  const few::RadialPair v = sm.singlet(q[0].flavour, q[1].flavour);
  std::vector<double> central, spin;
  for (const auto& x : req.at("r").items()) {
    const double r = x.number();
    if (!(r > 0)) throw std::invalid_argument("potential: r > 0 (GeV^-1)");
    double c = 0, s = 0;
    for (const auto& t : v.central) c += t.coef * radial_value(t, r);
    for (const auto& t : v.spin) s += t.coef * radial_value(t, r);
    central.push_back(c);
    spin.push_back(s);
  }
  Value out = Value::object();
  out.set("central_GeV", Value::list(central))
      .set("spin_coefficient_GeV", Value::list(spin));
  return out;
}

std::vector<std::string> strings(const Value& v) {
  std::vector<std::string> out;
  for (const auto& x : v.items()) out.push_back(x.str());
  return out;
}

Value fit(const Value& req) {
  only_keys(req, {"task", "options"}, "fit");
  const Value& v = req.at("options");
  only_keys(v, {"model",      "running",        "spin",
                "kinetic",    "systems",        "root",
                "pdg",        "basis",          "c",
                "mu_s",       "fit_mu_s",       "floor_GeV",
                "fix",        "free",           "shared",
                "multistart", "fit_widths",     "loo",
                "lmo",        "kfold",          "learning_curve",
                "bootstrap",  "mcmc",           "threads",
                "seed",       "optimize_basis", "one_loop",
                "mu_ref",     "lambda_qcd",     "gluon_mass",
                "nf"},
            "fit.options");
  RunOptions o;
  o.model = v.str("model", o.model);
  o.running = v.str("running", o.running);
  o.spin = v.str("spin", o.spin);
  o.kinetic = v.str("kinetic", o.kinetic);
  if (const Value* x = v.find("systems")) o.systems = strings(*x);
  o.root = v.str("root", o.root);
  o.pdg_file = v.str("pdg", o.pdg_file);
  o.basis = basis_of(v, o.basis);
  o.with_c = v.boolean("c", o.with_c);
  o.mu_s = v.number("mu_s", o.mu_s);
  o.fit_mu_s = v.boolean("fit_mu_s", o.fit_mu_s);
  o.fixed_floor = v.number("floor_GeV", o.fixed_floor);
  if (const Value* x = v.find("fix"))
    for (const auto& [name, val] : x->members())
      o.fixed.emplace_back(name, val.number());
  if (const Value* x = v.find("free")) o.freed = strings(*x);
  if (const Value* x = v.find("shared")) o.shared = strings(*x);
  o.multistart = v.integer("multistart", o.multistart);
  o.fit_widths = v.boolean("fit_widths", o.fit_widths);
  o.exact_loo = v.boolean("loo", o.exact_loo);
  o.lmo = v.boolean("lmo", o.lmo);
  o.kfold = v.integer("kfold", o.kfold);
  o.learning_curve = v.boolean("learning_curve", o.learning_curve);
  o.bootstrap = v.integer("bootstrap", o.bootstrap);
  o.mcmc = v.integer("mcmc", o.mcmc);
  o.threads = v.integer("threads", o.threads);
  o.seed =
      static_cast<unsigned long>(v.number("seed", static_cast<double>(o.seed)));
  o.optimize_basis = v.boolean("optimize_basis", o.optimize_basis);
  o.one_loop = v.boolean("one_loop", o.one_loop);
  o.mu_ref = v.number("mu_ref", o.mu_ref);
  o.lambda_qcd = v.number("lambda_qcd", o.lambda_qcd);
  o.gluon_mass = v.number("gluon_mass", o.gluon_mass);
  o.nf = v.integer("nf", o.nf);

  static std::atomic<int> counter{0};
  const auto path = std::filesystem::temp_directory_path() /
                    ("qs-fit-" + std::to_string(::getpid()) + "-" +
                     std::to_string(counter.fetch_add(1)) + ".json");
  o.json_out = path.string();
  struct Remove {
    std::filesystem::path p;
    ~Remove() {
      std::error_code ec;
      std::filesystem::remove(p, ec);
    }
  } cleanup{path};

  std::ostringstream log;
  const int status = qgem::run(o, log);
  Value out = Value::object();
  out.set("status", status).set("log", log.str());
  std::ifstream f(path);
  if (!f) throw std::runtime_error("fit: no run record written\n" + log.str());
  std::stringstream text;
  text << f.rdbuf();
  out.set("record", Value::parse(text.str()));
  return out;
}

Value models() {
  Value out = Value::object();
  out.set("fitted", Value(Value::Array{"A", "B"}))
      .set("published", Value(Value::Array{"AL1", "AL2", "AP1", "AP2"}))
      .set("fit_only", Value(Value::Array{"C", "D"}));
  return out;
}

// The model-selection rule applied to the records of a sweep.
Value selection(const Value& req) {
  only_keys(req, {"task", "results", "pdg", "rule"}, "selection");
  const std::string results = req.at("results").str();
  const std::string pdg = req.str("pdg", "data/pdg-2026.0.sqlite");
  const std::string rule = req.str("rule", "pm");
  double scale = 0;  // of the a-priori floor
  if (rule == "apriori")
    scale = 1.0;
  else if (rule == "apriori_half")
    scale = 0.5;
  else if (rule == "apriori_double")
    scale = 2.0;
  else if (rule != "pm")
    throw std::invalid_argument(
        "selection: rule pm, apriori, apriori_half or apriori_double");
  const auto main = analysis::load_records(results + "/main");
  const auto nested = analysis::load_records(results + "/nested");
  const auto graded = analysis::merge_systems(
      analysis::load_records(results + (scale > 0 ? "/" + rule : "/floor2")));
  const auto tags = analysis::physical_set(main);
  std::array<double, 2> floors{};
  Value declared = Value::object();
  if (scale > 0) {
    const auto f = analysis::apriori_floors(main, tags);
    for (int k = 0; k < 2; ++k) {
      floors[k] = scale * f[k].value;
      Value x = Value::object();
      x.set("value", floors[k]);
      x.set("apriori_lo", f[k].lo);
      x.set("apriori_hi", f[k].hi);
      declared.set(analysis::kSystems[k], std::move(x));
    }
  } else {
    floors = analysis::pooled_floors(main, tags);
    for (int k = 0; k < 2; ++k) {
      Value x = Value::object();
      x.set("value", floors[k]);
      declared.set(analysis::kSystems[k], std::move(x));
    }
  }
  const PdgDatabase db(pdg);
  const auto window = analysis::quark_mass_window(db);
  const auto sel =
      analysis::select_both({main, graded, nested, tags, floors, window});
  Value out = Value::object();
  out.set("rule", rule);
  out.set("floors_mev", std::move(declared));
  out.set("quark_mass_window_GeV",
          Value::list(std::array<double, 2>{window.first, window.second}));
  out.set("physical_set", Value::list(tags));
  out.set("winner", sel.winner ? Value(*sel.winner) : Value());
  out.set("best_compromise",
          sel.best_compromise ? Value(*sel.best_compromise) : Value());
  out.set("rows", Value(sel.rows));
  out.set("csv", analysis::to_csv(sel.rows));
  return out;
}

}  // namespace

// --8<-- [start:run]
Value run(const Value& req) {
  const std::string task = req.at("task").str();
  Value result;
  if (task == "version") {
    only_keys(req, {"task"}, "version");
    result = Value::object();
  } else if (task == "models") {
    only_keys(req, {"task"}, "models");
    result = models();
  } else if (task == "potential") {
    result = potential(req);
  } else if (task == "spectrum") {
    result = spectrum(req);
  } else if (task == "system") {
    result = system(req);
  } else if (task == "selection") {
    result = selection(req);
  } else if (task == "fit") {
    result = fit(req);
  } else {
    throw std::invalid_argument(
        "task: version|models|potential|spectrum|system|selection|fit, got " +
        task);
  }
  Value out = Value::object();
  out.set("ok", true)
      .set("version", version())
      .set("request", req)
      .set("result", std::move(result));
  return out;
}
// --8<-- [end:run]

std::string run_text(const std::string& request) noexcept {
  try {
    try {
      return run(Value::parse(request)).dump();
    } catch (const std::exception& e) {
      Value out = Value::object();
      out.set("ok", false).set("version", version()).set("error", e.what());
      return out.dump();
    }
  } catch (...) {
    return R"({"ok":false,"error":"out of memory or unknown failure"})";
  }
}

}  // namespace qgem::api
