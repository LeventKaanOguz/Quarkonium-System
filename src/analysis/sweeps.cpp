#include "analysis/sweeps.hpp"

#include <fcntl.h>
#include <spawn.h>
#include <sys/wait.h>
#include <unistd.h>

#include <algorithm>
#include <atomic>
#include <cerrno>
#include <chrono>
#include <cmath>
#include <csignal>
#include <cstdio>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <functional>
#include <iostream>
#include <mutex>
#include <optional>
#include <regex>
#include <set>
#include <sstream>
#include <stdexcept>
#include <thread>

extern char** environ;

namespace qgem::analysis {

namespace fs = std::filesystem;
using api::Value;
using Args = std::vector<std::string>;

namespace {

// representative models: the best of each family and the worked fit
const Args kRepresentative{"A-apt-coff-smeared", "A-frozen-coff-smeared",
                           "A-gi-coff-smeared",  "A-const-coff-first",
                           "B-gi-coff-smeared",  "C-gi-coff-s",
                           "D-const-coff-s",     "D-gi-coff-s"};
// degenerate contrasts for the error methods (the sigma0 form of GI)
const Args kContrasts{"D-gi-coff", "D-free-coff"};
const Args kBasisGridSet{"A-apt-coff-smeared", "D-const-coff-s"};
// the model whose per-state diagnostics define the floor shapes
const std::string kReference = "A-apt-coff-smeared";
const Args kReplicas{"A-const-coff-first", "B-apt-coff-first", "C-const-coff-s",
                     "D-gi-coff-s"};
const Args kComplexFirst{"A-const-coff-first", "B-apt-coff-first",
                         "A-apt-coff-smeared", "B-const-coff-smeared"};
const Args kComplexArgs{"--basis", "25,0.05,15", "--complex", "6,0.8,15,0.5"};
const Args kScreenSet{"B-apt-coff-first", "D-gi-coff-s"};
const Args kStudyNames{"gi-levels-closure", "gi-levels-exact",
                       "complex-levels"};

bool contains(const Args& v, const std::string& x) {
  return std::find(v.begin(), v.end(), x) != v.end();
}
bool ends(const std::string& s, const std::string& with) {
  return s.ends_with(with);
}
bool has(const std::string& s, const std::string& what) {
  return s.find(what) != std::string::npos;
}
Args split(const std::string& s, char sep) {
  Args out(1);
  for (char c : s)
    if (c == sep)
      out.emplace_back();
    else
      out.back() += c;
  return out;
}
std::string join(const Args& p, const std::string& sep) {
  std::string s;
  for (std::size_t i = 0; i < p.size(); ++i) s += (i ? sep : "") + p[i];
  return s;
}
std::string number(const char* fmt, double v) {
  char buf[64];
  std::snprintf(buf, sizeof buf, fmt, v);
  return buf;
}
Args operator+(Args a, const Args& b) {
  a.insert(a.end(), b.begin(), b.end());
  return a;
}

}  // namespace

std::vector<std::string> nested_nulls(const std::string& tag) {
  Args out;
  if (ends(tag, "-s")) {  // modified GI: the same nesting
    for (const auto& n : nested_nulls(tag.substr(0, tag.size() - 2)))
      if (has(n, "-coff")) out.push_back(n + "-s");
    return out;
  }
  Args parts = split(tag, '-');
  if (contains(parts, "con")) {  // additive constant c -> 0
    for (auto& p : parts)
      if (p == "con") p = "coff";
    out.push_back(join(parts, "-"));
  }
  if (ends(tag, "-fitmu")) {  // mu_s fixed, or mu_s -> 0 (A, C)
    const std::string base = tag.substr(0, tag.size() - 6);
    out.push_back(base);
    out.push_back((base[0] == 'B' ? "A" : "C") + base.substr(1));
  }
  if ((tag[0] == 'C' || tag[0] == 'D') && has(tag, "-free-")) {
    std::string t = tag;  // free GI amplitudes -> GI values
    t.replace(t.find("-free-"), 6, "-gi-");
    out.push_back(t);
  }
  return out;
}

namespace {

int depth(const std::string& tag) {
  int d = 0;
  for (const auto& n : nested_nulls(tag)) d = std::max(d, 1 + depth(n));
  return d;
}

// The records a sweep is built from, read once each.
class Store {
 public:
  explicit Store(std::string root) : root_(std::move(root)) {}

  const Value* find(const std::string& sweep, const std::string& name) {
    const std::string path = root_ + "/" + sweep + "/" + name + ".json";
    auto it = cache_.find(path);
    if (it == cache_.end()) {
      std::unique_ptr<Value> v;
      if (fs::exists(path)) {
        std::ifstream f(path);
        std::stringstream text;
        text << f.rdbuf();
        try {
          v = std::make_unique<Value>(Value::parse(text.str()));
        } catch (const std::exception& e) {
          throw std::runtime_error(path + ": " + e.what());
        }
      }
      it = cache_.emplace(path, std::move(v)).first;
    }
    return it->second.get();
  }
  const Records& main() {
    if (!main_) {
      main_.emplace();
      for (const auto& c : configurations())
        if (const Value* v = find("main", c.tag)) main_->emplace(c.tag, *v);
    }
    return *main_;
  }
  const Args& physical() {
    if (!physical_) physical_ = physical_set(main());
    return *physical_;
  }

 private:
  std::string root_;
  std::map<std::string, std::unique_ptr<Value>> cache_;
  std::optional<Records> main_;
  std::optional<Args> physical_;
};

// --start arguments: the minima stored in results/<source>/ for `tag` and for
// the models nested in it. A nested model's minimum is a point of the extended
// model, so starting there guarantees chi2(extended) <= chi2(null). A source
// "sweep:-suffix" reads <tag>-suffix.json.
Args seeds(Store& store, const std::string& tag, const Args& sources) {
  using Params = std::vector<std::pair<std::string, double>>;
  const auto get = [](Params& p, const std::string& k) -> double* {
    for (auto& [name, v] : p)
      if (name == k) return &v;
    return nullptr;
  };
  Args family = Args{tag} + nested_nulls(tag);
  if (ends(tag, "-s")) {  // also the sigma0 parametrisation
    const std::string base = tag.substr(0, tag.size() - 2);
    family = family + (Args{base} + nested_nulls(base));
  }
  Args out;
  std::vector<std::pair<std::string, Params>> seen;
  for (const auto& t : family)
    for (const auto& source : sources) {
      const auto colon = source.find(':');
      const std::string sweep = source.substr(0, colon);
      const std::string suffix =
          colon == std::string::npos ? "" : source.substr(colon + 1);
      const Value* run = store.find(sweep, t + suffix);
      if (!run) continue;
      for (const auto& s : run->at("systems").items()) {
        const std::string system = s.str("system", "");
        const Value* an = s.find("analysis");
        if ((system != "ccbar" && system != "bbar") || !an ||
            !an->find("value"))
          continue;
        Params kv;
        const auto& names = an->at("names").items();
        const auto& values = an->at("value").items();
        for (std::size_t i = 0; i < std::min(names.size(), values.size()); ++i)
          kv.emplace_back(names[i].str(), values[i].is_null()
                                              ? std::nan("")
                                              : values[i].number());
        if (ends(tag, "-s") && get(kv, "sigma0")) {
          // the same sigma12 with sigma0 -> 0.1
          const double m = *get(kv, "m1"), s0 = *get(kv, "sigma0");
          const double s12 = s0 * s0 + std::pow(1.55 * m, 2);
          std::erase_if(kv, [](const auto& p) { return p.first == "sigma0"; });
          const double slope = std::sqrt(std::max(s12 - 0.01, 1e-6)) / m;
          if (double* old = get(kv, "s"))
            *old = slope;
          else
            kv.emplace_back("s", slope);
        }
        if (contains(split(tag, '-'), "fitmu") && !get(kv, "mu_s"))
          kv.emplace_back("mu_s", 1.2e-4);  // B -> A, D -> C at the boundary
        bool again = false;                 // the same minimum twice
        for (auto& [sy, old] : seen) {
          if (sy != system || old.size() != kv.size()) continue;
          bool same = true;
          for (auto& [k, v] : kv) {
            const double* o = get(old, k);
            same =
                same && o && std::fabs(v - *o) <= 1e-3 * std::fabs(*o) + 1e-9;
          }
          again = again || same;
        }
        if (again) continue;
        seen.emplace_back(system, kv);
        std::string start = system + ":";
        for (std::size_t i = 0; i < kv.size(); ++i)
          start += (i ? "," : "") + kv[i].first + "=" +
                   number("%.10g", kv[i].second);
        out.push_back("--start");
        out.push_back(start);
      }
    }
  return out;
}

Args restarts(const std::string& tag, int nr, int gi) {
  return {"--multistart",
          std::to_string(tag[0] == 'C' || tag[0] == 'D' ? gi : nr)};
}

// bootstrap and MCMC sizes: a relativized fit costs about 100 times more
Args stats_args(const std::string& tag) {
  if (tag[0] == 'C' || tag[0] == 'D')
    return {"--bootstrap", "100", "--mcmc", "1500", "--threads", "8", "--loo"};
  return {"--bootstrap", "400", "--mcmc", "6000", "--threads", "4", "--loo"};
}

// flavour-independent parameters beyond b, where the model has one
std::string joint_shared(const std::string& tag) {
  const std::string run = split(tag, '-')[1];
  if ((tag[0] == 'A' || tag[0] == 'B') &&
      (run == "apt" || run == "frozen" || run == "gi"))
    return "b,alpha_s";
  if ((tag[0] == 'C' || tag[0] == 'D') && ends(tag, "-s")) return "b,s";
  return "";
}

Args shape_args(Store& store, const std::string& shape) {
  const Value* ref = store.find("main", kReference);
  Args out;
  if (!ref) return out;
  const std::string key = shape == "v2"   ? "v2"
                          : shape == "p4" ? "p4_term_GeV"
                                          : "r_rms_fm";
  for (const auto& s : ref->at("systems").items()) {
    const std::string system = s.str("system", "");
    if (system != "ccbar" && system != "bbar") continue;
    double sum = 0;
    int n = 0;
    for (const auto& x : s.at("states").items())
      if (truthy(x, "in_fit")) {
        const double v = number_or_nan(x, key);
        sum += v * v;
        ++n;
      }
    const double scale = std::sqrt(sum / n);
    std::vector<std::string> w;
    for (const auto& x : s.at("states").items())
      w.push_back(x.str("label", "") + "=" +
                  number("%.6g", number_or_nan(x, key) / scale));
    out.push_back("--floor-weights");
    out.push_back(system + ":" + join(w, ","));
  }
  return out;
}

Args args_of(const std::string& tag) {
  for (const auto& c : configurations())
    if (c.tag == tag) return c.args;
  throw std::invalid_argument("no configuration " + tag);
}

std::vector<Job> build(Store& st, const std::string& sweep) {
  const auto cfg = configurations();
  std::vector<Job> out;
  // every configuration that passes `keep`
  const auto each = [&](const std::function<bool(const std::string&)>& keep,
                        const std::function<Args(const Configuration&)>& args,
                        const std::string& suffix = "") {
    for (const auto& c : cfg)
      if (keep(c.tag)) out.push_back({c.tag + suffix, args(c)});
  };
  const auto all = [](const std::string&) { return true; };
  const auto physical = [&](const std::string& t) {
    return contains(st.physical(), t);
  };
  const auto from_main = [&](const Configuration& c, const Args& extra,
                             int nr = 0, int gi = 0) {
    return c.args + extra + restarts(c.tag, nr, gi) +
           seeds(st, c.tag, {"main"});
  };
  // per configuration and system, at a declared error per system (MeV)
  const auto per_system =
      [&](const std::array<double, 2>& floor,
          const std::function<bool(const std::string&)>& k) {
        for (const auto& c : cfg) {
          if (!k(c.tag)) continue;
          for (int i = 0; i < 2; ++i) {
            const std::string sy = kSystems[i];
            out.push_back({c.tag + "-" + sy,
                           c.args +
                               Args{"--systems", sy, "--floor",
                                    number("%.6g", floor[i])} +
                               restarts(c.tag, 4, 0) +
                               seeds(st, c.tag, {"main", "floor2:-" + sy})});
          }
        }
      };

  if (sweep == "lm") {
    each(all, [](const auto& c) { return c.args + Args{"--multistart", "8"}; });
  } else if (sweep == "minuit") {
    each(all, [](const auto& c) {
      return c.args + Args{"--fitter", "minuit2", "--minuit-check"};
    });
  } else if (sweep == "main") {
    each(all, [&](const auto& c) {
      return c.args + restarts(c.tag, 8, 3) + Args{"--loo", "--wf-band"} +
             seeds(st, c.tag, {"lm", "minuit"});
    });
  } else if (sweep == "floor0") {
    each(physical, [&](const auto& c) {
      return c.args + Args{"--floor", "0"} + restarts(c.tag, 4, 0) +
             seeds(st, c.tag, {"main"});
    });
  } else if (sweep == "floor") {
    each(all, [&](const auto& c) {
      return c.args + Args{"--floor", "10"} + restarts(c.tag, 4, 0) +
             seeds(st, c.tag, {"main"});
    });
  } else if (sweep == "floor2") {
    per_system(pooled_floors(st.main(), st.physical()), all);
  } else if (sweep == "joint") {
    each(physical,
         [&](const auto& c) { return from_main(c, {"--shared", "b"}); });
  } else if (sweep == "widths") {
    each(physical,
         [&](const auto& c) { return from_main(c, {"--fit-widths"}); });
  } else if (sweep == "joint2") {
    each(
        [&](const std::string& t) {
          return physical(t) && !joint_shared(t).empty();
        },
        [&](const auto& c) {
          return from_main(c, {"--shared", joint_shared(c.tag)});
        });
  } else if (sweep == "cv") {
    each(all, [&](const auto& c) {
      return from_main(c, {"--lmo", "--kfold", "4", "--learning-curve"});
    });
  } else if (sweep == "stats") {
    each(
        [&](const std::string& t) {
          return physical(t) || contains(kContrasts, t);
        },
        [&](const auto& c) {
          return c.args + stats_args(c.tag) + seeds(st, c.tag, {"main"});
        });
  } else if (sweep == "nested") {
    each(all, [&](const auto& c) {
      return from_main(c, {"--nested-check", "0.1"});
    });
  } else if (sweep == "bopt") {
    each([](const std::string& t) { return contains(kRepresentative, t); },
         [&](const auto& c) { return from_main(c, {"--optimize-basis"}); });
  } else if (sweep == "bgrid") {
    for (const auto& c : cfg) {
      if (!contains(kBasisGridSet, c.tag)) continue;
      for (const char* r1 : {"0.01", "0.02", "0.05", "0.1", "0.2"})
        for (const char* rm : {"8", "15", "30", "60", "120"})
          out.push_back(
              {c.tag + "-r" + r1 + "-R" + rm,
               from_main(c, {"--basis", std::string("37,") + r1 + "," + rm})});
    }
  } else if (sweep == "shape") {
    for (const auto& c : cfg) {
      if (!physical(c.tag)) continue;
      for (const char* sh : {"v2", "p4", "r"})
        out.push_back({c.tag + "-" + sh, c.args + shape_args(st, sh) +
                                             restarts(c.tag, 4, 0) +
                                             Args{"--loo", "--lmo"} +
                                             seeds(st, c.tag, {"main"})});
    }
  } else if (sweep == "rel") {
    each(
        [](const std::string& t) {
          const Args p = split(t, '-');
          return (t[0] == 'A' || t[0] == 'B') &&
                 (p[1] == "gi" || p[1] == "frozen" || p[1] == "apt") &&
                 has(t, "-coff-") && (p[3] == "first" || p[3] == "smeared") &&
                 !ends(t, "fitmu");
        },
        [&](const auto& c) {
          return c.args + Args{"--kinetic", "rel"} + restarts(c.tag, 8, 0) +
                 Args{"--loo", "--lmo", "--nested-check", "0.1"} +
                 seeds(st, c.tag, {"main"});
        },
        "-rel");
  } else if (sweep == "rep") {
    for (const auto& t : kReplicas)
      out.push_back({t, args_of(t) + restarts(t, 8, 3) + Args{"--loo"} +
                            seeds(st, t, {"main"})});
  } else if (sweep == "oneloop") {
    for (const std::string t : {"A-const-coff-first", "B-const-coff-first"}) {
      const Args a = args_of(t), sd = seeds(st, t, {"main"});
      out.push_back(
          {t + "-tree", a + Args{"--multistart", "20", "--loo"} + sd});
      for (const char* mu : {"1", "2", "3"})
        out.push_back({t + "-ol" + mu, a +
                                           Args{"--one-loop", "--mu-ref", mu,
                                                "--multistart", "20", "--loo"} +
                                           sd});
    }
  } else if (sweep == "cx") {
    // every configuration of Models A and B (C and D have real-range
    // relativistic matrices only): the physical-set-like variants first
    const auto like_physical = [](const std::string& t) {
      return has(t, "-coff-") && !ends(t, "fitmu") && !ends(t, "-none");
    };
    Args order = kComplexFirst, later;
    for (const auto& c : cfg) {
      if ((c.tag[0] != 'A' && c.tag[0] != 'B') ||
          contains(kComplexFirst, c.tag))
        continue;
      (like_physical(c.tag) ? order : later).push_back(c.tag);
    }
    for (const auto& t : order + later)
      out.push_back(
          {t + "-cx", args_of(t) + kComplexArgs + seeds(st, t, {"main"})});
  } else if (sweep == "screen") {
    for (const auto& t : kScreenSet) {
      const Args a = args_of(t), sd = seeds(st, t, {"main"});
      out.push_back(
          {t + "-fit", a + Args{"--fit-mu-s"} + sd + restarts(t, 8, 3)});
      out.push_back({t + "-shared", a + Args{"--fit-mu-s", "--shared", "mu_s"} +
                                        sd + restarts(t, 8, 3)});
      for (const char* mu : {"0.02", "0.05", "0.1", "0.2", "0.3", "0.5"})
        out.push_back(
            {t + "-mu" + mu, a + Args{"--mu-s", mu} + sd + restarts(t, 4, 2)});
    }
  } else if (sweep == "studies") {
    out.push_back({"gi-levels-closure", {"gi-levels"}});
    out.push_back({"gi-levels-exact", {"gi-levels", "--sandwich", "exact"}});
    out.push_back({"complex-levels", {"complex-levels"}});
    for (const char* sg : {"0.8", "1.13", "2.0", "3.0"})
      out.push_back({std::string("contact-r0-sigma") + sg,
                     {"contact-r0", "--sigma", sg}});
  } else if (sweep == "apriori" || sweep == "apriori_half" ||
             sweep == "apriori_double") {
    const double scale = sweep == "apriori"        ? 1.0
                         : sweep == "apriori_half" ? 0.5
                                                   : 2.0;
    const auto f = apriori_floors(st.main(), st.physical());
    per_system({scale * f[0].value, scale * f[1].value}, physical);
  } else {
    throw std::invalid_argument("no sweep " + sweep);
  }
  return out;
}

// Runs a command, collecting stdout and stderr in files; the exit status
// (negative: killed by a signal).
int execute(const std::string& binary, const Args& args,
            const std::string& out_path, const std::string& err_path) {
  std::vector<char*> argv;
  argv.push_back(const_cast<char*>(binary.c_str()));
  for (const auto& a : args) argv.push_back(const_cast<char*>(a.c_str()));
  argv.push_back(nullptr);
  posix_spawn_file_actions_t files;
  posix_spawn_file_actions_init(&files);
  posix_spawn_file_actions_addopen(&files, 1, out_path.c_str(),
                                   O_WRONLY | O_CREAT | O_TRUNC, 0644);
  posix_spawn_file_actions_addopen(&files, 2, err_path.c_str(),
                                   O_WRONLY | O_CREAT | O_TRUNC, 0644);
  pid_t pid = 0;
  const int rc =
      posix_spawn(&pid, binary.c_str(), &files, nullptr, argv.data(), environ);
  posix_spawn_file_actions_destroy(&files);
  if (rc != 0)
    throw std::runtime_error("cannot start " + binary + ": " +
                             std::strerror(rc));
  int status = 0;
  while (waitpid(pid, &status, 0) < 0)
    if (errno != EINTR) throw std::runtime_error("waitpid failed");
  return WIFEXITED(status) ? WEXITSTATUS(status) : -WTERMSIG(status);
}

std::string slurp(const std::string& path) {
  std::ifstream f(path, std::ios::binary);
  std::stringstream s;
  s << f.rdbuf();
  return s.str();
}

struct Progress {
  std::mutex mutex;
  int done = 0, total = 0, failed = 0;
  void report(const std::string& sweep, const std::string& tag,
              const std::string& status, double seconds) {
    const std::lock_guard<std::mutex> lock(mutex);
    ++done;
    if (status.rfind("FAILED", 0) == 0) ++failed;
    std::printf("%-7s [%3d/%d] %-34s %-10s %7.1fs\n", sweep.c_str(), done,
                total, tag.c_str(), status.c_str(), seconds);
    std::fflush(stdout);
  }
};

// one run: <dir>/<tag>.json (and .txt, .log); skipped if the JSON exists
void run_one(const std::string& sweep, const Job& job, const RunOptions& opt,
             const std::string& binary, Progress& progress) {
  const bool study = sweep == "studies";
  const std::string base = opt.results + "/" + sweep + "/" + job.tag;
  const std::string done = base + (study ? ".txt" : ".json");
  if (fs::exists(done)) {
    progress.report(sweep, job.tag, "cached", 0.0);
    return;
  }
  const auto start = std::chrono::steady_clock::now();
  Args args = job.args;
  if (!study) {
    if (!opt.pdg.empty()) args = args + Args{"--pdg", opt.pdg};
    args = args + Args{"--out", base + ".json", "--log", base + ".log"};
  }
  std::string status = "ok";
  try {
    const int rc = execute(binary, args, base + ".out", base + ".err");
    if (rc != 0) status = "FAILED (" + std::to_string(rc) + ")";
    std::string text = slurp(base + ".out");
    const std::string err = slurp(base + ".err");
    if (study) text = "# qgem_study " + join(job.args, " ") + "\n" + text;
    if (!err.empty()) text += "\n# stderr:\n" + err;
    // a failed study is not "done": keep its output under another name
    std::ofstream(study && rc != 0 ? base + ".failed" : base + ".txt") << text;
  } catch (const std::exception& e) {
    status = std::string("FAILED: ") + e.what();
  }
  fs::remove(base + ".out");
  fs::remove(base + ".err");
  const std::chrono::duration<double> dt =
      std::chrono::steady_clock::now() - start;
  progress.report(sweep, job.tag, status, dt.count());
}

int run_one_sweep(const std::string& sweep, const RunOptions& opt,
                  const std::string& binary) {
  fs::create_directories(opt.results + "/" + sweep);
  const auto jobs = sweep_jobs(opt.results, sweep, opt.only);
  // floor2 seeds include floor2 results of the nested models: run by depth,
  // and rebuild the job list (it reads those seeds) for every wave
  std::vector<Args> waves(1);
  if (sweep == "floor2") {
    waves.clear();
    for (int d = 0; d < 5; ++d) {
      waves.emplace_back();
      for (const auto& j : jobs)
        if (depth(j.tag.substr(0, j.tag.rfind('-'))) == d)
          waves.back().push_back(j.tag);
    }
  } else {
    for (const auto& j : jobs) waves[0].push_back(j.tag);
  }
  Progress progress;
  progress.total = static_cast<int>(jobs.size());
  for (std::size_t w = 0; w < waves.size(); ++w) {
    if (waves[w].empty()) continue;
    std::vector<Job> todo;
    for (auto& j : w == 0 ? jobs : sweep_jobs(opt.results, sweep, opt.only))
      if (contains(waves[w], j.tag)) todo.push_back(j);
    std::atomic<std::size_t> next{0};
    std::vector<std::thread> pool;
    for (int t = 0; t < std::max(1, opt.jobs); ++t)
      pool.emplace_back([&] {
        for (std::size_t i = next++; i < todo.size(); i = next++)
          run_one(sweep, todo[i], opt, binary, progress);
      });
    for (auto& t : pool) t.join();
  }
  return progress.failed;
}

// a copy of a binary, so that rebuilding during a sweep cannot affect it
class Frozen {
 public:
  Frozen(const std::string& source, const std::string& directory) {
    if (!fs::exists(source))
      throw std::runtime_error("build first: " + source + " not found");
    path_ = directory + "/." + fs::path(source).filename().string() + "-" +
            std::to_string(getpid());
    fs::copy_file(source, path_, fs::copy_options::overwrite_existing);
  }
  ~Frozen() {
    std::error_code ignored;
    fs::remove(path_, ignored);
  }
  Frozen(const Frozen&) = delete;
  Frozen& operator=(const Frozen&) = delete;
  const std::string& path() const { return path_; }

 private:
  std::string path_;
};

}  // namespace

const std::vector<std::string>& sweep_names() {
  static const std::vector<std::string> names{
      "lm",      "minuit",  "main",         "floor0",
      "floor",   "floor2",  "joint",        "joint2",
      "widths",  "cv",      "stats",        "nested",
      "bopt",    "bgrid",   "shape",        "rel",
      "rep",     "oneloop", "cx",           "screen",
      "studies", "apriori", "apriori_half", "apriori_double"};
  return names;
}

std::vector<Job> sweep_jobs(const std::string& results,
                            const std::string& sweep, const std::string& only) {
  Store store(results);
  const std::regex match(only);
  std::vector<Job> out;
  for (auto& j : build(store, sweep)) {
    if (!only.empty() && !std::regex_search(j.tag, match)) continue;
    // qgem defaults to Minuit2 in a ROOT build; every sweep except `minuit`
    // uses seeded Levenberg-Marquardt explicitly
    if (sweep != "minuit" && sweep != "studies")
      j.args = Args{"--fitter", "lm"} + j.args;
    out.push_back(std::move(j));
  }
  if (sweep != "studies")  // the slow ones first
    std::stable_sort(out.begin(), out.end(), [](const Job& a, const Job& b) {
      const auto fast = [](const Job& j) {
        return j.tag[0] != 'C' && j.tag[0] != 'D';
      };
      return fast(a) < fast(b);
    });
  return out;
}

int run_sweeps(const std::string& sweep, const RunOptions& opt) {
  if (sweep != "all" && !contains(sweep_names(), sweep))
    throw std::invalid_argument("no sweep " + sweep);
  fs::create_directories(opt.results);
  const std::string pidfile = opt.results + "/sweep-" + sweep + ".pid";
  if (opt.stoppable && fs::exists(pidfile))
    throw std::runtime_error("sweep " + sweep + " is already running (pid " +
                             slurp(pidfile) + "); stop it first");
  const bool studies = sweep == "studies", all = sweep == "all";
  std::unique_ptr<Frozen> fit, study;
  if (!studies) fit = std::make_unique<Frozen>(opt.qgem, opt.results);
  if (studies || all)
    study = std::make_unique<Frozen>(opt.qgem_study, opt.results);
  if (opt.stoppable) {
    if (getpgrp() != getpid() && setpgid(0, 0) != 0)
      throw std::runtime_error("cannot start a process group");
    std::ofstream(pidfile) << getpgrp();
  }
  int failed = 0;
  try {
    for (const auto& s : all ? sweep_names() : Args{sweep})
      failed +=
          run_one_sweep(s, opt, s == "studies" ? study->path() : fit->path());
  } catch (...) {
    if (opt.stoppable) fs::remove(pidfile);
    throw;
  }
  if (opt.stoppable) fs::remove(pidfile);
  return failed;
}

int stop_sweeps(const std::string& results) {
  int stopped = 0;
  if (fs::is_directory(results))
    for (const auto& e : fs::directory_iterator(results)) {
      const std::string name = e.path().filename().string();
      if (name.rfind("sweep-", 0) != 0 || e.path().extension() != ".pid")
        continue;
      const long group =
          std::strtol(slurp(e.path().string()).c_str(), nullptr, 10);
      if (group > 1 && kill(static_cast<pid_t>(-group), SIGTERM) == 0) {
        std::cout << "stopped " << name << " (process group " << group << ")\n";
        ++stopped;
      } else {
        std::cout << name << ": had already finished\n";
      }
      fs::remove(e.path());
    }
  if (stopped == 0) std::cout << "no sweep was running\n";
  return stopped;
}

}  // namespace qgem::analysis
