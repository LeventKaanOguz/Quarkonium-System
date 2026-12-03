#include "analysis/records.hpp"

#include <Eigen/Cholesky>
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <functional>
#include <limits>
#include <sstream>
#include <stdexcept>

#include "core/types.hpp"
#include "stats/stats.hpp"

namespace qgem::analysis {

using api::Value;

namespace {
constexpr double kNaN = std::numeric_limits<double>::quiet_NaN();

std::vector<std::string> split(const std::string& s, char sep) {
  std::vector<std::string> out(1);
  for (char c : s)
    if (c == sep)
      out.emplace_back();
    else
      out.back() += c;
  return out;
}

Vec numbers(const Value& a) {
  Vec v(a.items().size());
  for (Eigen::Index i = 0; i < v.size(); ++i) v(i) = a.items()[i].number();
  return v;
}
Mat matrix(const Value& a) {
  const auto n = static_cast<Eigen::Index>(a.items().size());
  Mat m(n, n);
  for (Eigen::Index i = 0; i < n; ++i) {
    const Vec row = numbers(a.items()[i]);
    if (row.size() != n) throw std::invalid_argument("records: not square");
    m.row(i) = row.transpose();
  }
  return m;
}

struct Block {
  Vec r;  // residuals
  Mat V;  // experimental covariance
  Vec w;  // floor weights
  int nu = 0;
};

// sum_m r^T (V + sigma^2 W^2)^-1 r - target
double excess(const std::vector<Block>& blocks, double sigma, double target) {
  double s = -target;
  for (const auto& b : blocks) {
    Mat C = b.V;
    C.diagonal() += (sigma * b.w).array().square().matrix();
    s += b.r.dot(C.ldlt().solve(b.r));
  }
  return s;
}

// the sigma (GeV) solving excess = 0; 0 if already below the target at 0
double solve_floor(const std::vector<Block>& blocks, double target) {
  if (!(excess(blocks, 0.0, target) > 0)) return 0.0;
  double lo = 0.0, hi = 0.01;
  while (excess(blocks, hi, target) > 0) {
    lo = hi;
    hi *= 2;
    if (hi > 1e3) throw std::runtime_error("pooled floor: no solution");
  }
  for (int i = 0; i < 100 && hi - lo > 1e-15; ++i) {
    const double mid = 0.5 * (lo + hi);
    (excess(blocks, mid, target) > 0 ? lo : hi) = mid;
  }
  return 0.5 * (lo + hi);
}

// the block of the fitted states of system `s` with the residual of `of`;
// false if a residual is missing
bool block_of(const Value& s, const std::function<double(const Value&)>& of,
              Block& out) {
  std::vector<double> r, w;
  for (const auto& x : s.at("states").items()) {
    if (!truthy(x, "in_fit")) continue;
    r.push_back(of(x));
    w.push_back(x.number("floor_w", 1.0));
    if (!std::isfinite(r.back())) return false;
  }
  if (r.empty()) return false;
  out.r = Eigen::Map<Vec>(r.data(), r.size());
  out.w = Eigen::Map<Vec>(w.data(), w.size());
  out.V = matrix(s.at("V_exp_GeV2"));
  out.nu = s.at("nu").integer();
  if (out.V.rows() != out.r.size())
    throw std::invalid_argument("records: V_exp does not match the states");
  return true;
}

double condition_of(const Value& s) {
  const double c = number_or_nan(s.at("analysis"), "condition");
  return std::isfinite(c) && c != 0 ? c
                                    : std::numeric_limits<double>::infinity();
}

std::string format(const char* fmt, double v) {
  if (std::isnan(v)) return "nan";
  char buf[64];
  std::snprintf(buf, sizeof buf, fmt, v);
  return buf;
}

std::string cell(const Value& v, const char* number) {
  switch (v.type()) {
    case Value::Type::Null:
      return "";
    case Value::Type::Bool:
      return v.boolean() ? "True" : "False";
    case Value::Type::Number:
      return format(number, v.number());
    case Value::Type::String:
      return v.str();
    case Value::Type::Array: {
      std::string s;
      for (const auto& x : v.items())
        s += (s.empty() ? "" : "; ") + cell(x, number);
      return s;
    }
    case Value::Type::Object: {
      std::string s;
      for (const auto& [k, x] : v.members())
        s += (s.empty() ? "" : "; ") + k + ": " + format("%.2f", x.number());
      return s;
    }
  }
  return "";
}

std::string csv_field(const std::string& s) {
  if (s.find_first_of(",\"\r\n") == std::string::npos) return s;
  std::string out = "\"";
  for (char c : s) {
    if (c == '"') out += '"';
    out += c;
  }
  return out + "\"";
}

}  // namespace

Records load_records(const std::string& directory) {
  namespace fs = std::filesystem;
  if (!fs::is_directory(directory))
    throw std::invalid_argument("no directory " + directory);
  Records out;
  for (const auto& e : fs::directory_iterator(directory)) {
    if (e.path().extension() != ".json") continue;
    std::ifstream f(e.path());
    std::stringstream text;
    text << f.rdbuf();
    try {
      out.emplace(e.path().stem().string(), Value::parse(text.str()));
    } catch (const std::exception& err) {
      throw std::runtime_error(e.path().string() + ": " + err.what());
    }
  }
  return out;
}

const Value* system_of(const Value& record, const std::string& name) {
  for (const auto& s : record.at("systems").items())
    if (s.str("system", "") == name) return &s;
  return nullptr;
}

double number_or_nan(const Value& v, const std::string& key) {
  const Value* x = v.find(key);
  return x && x->type() == Value::Type::Number ? x->number() : kNaN;
}

bool truthy(const Value& v, const std::string& key) {
  const Value* x = v.find(key);
  if (!x) return false;
  switch (x->type()) {
    case Value::Type::Null:
      return false;
    case Value::Type::Bool:
      return x->boolean();
    case Value::Type::Number:
      return x->number() != 0;
    case Value::Type::String:
      return !x->str().empty();
    case Value::Type::Array:
      return !x->items().empty();
    case Value::Type::Object:
      return !x->members().empty();
  }
  return false;
}

Records merge_systems(const Records& runs) {
  std::map<std::string, std::pair<Value, Value::Array>> parts;
  std::map<std::string, std::string> first;  // the first file of each tag
  for (const auto& [key, r] : runs) {
    const auto at = key.rfind('-');
    if (at == std::string::npos)
      throw std::invalid_argument("run \"" + key + "\": not <tag>-<system>");
    const std::string tag = key.substr(0, at), sys = key.substr(at + 1);
    auto [it, fresh] = parts.try_emplace(tag);
    if (fresh) it->second.first = r.at("config");
    const auto [f, new_tag] = first.try_emplace(tag, key + ".json");
    if (!new_tag) f->second = std::min(f->second, key + ".json");
    for (const auto& s : r.at("systems").items())
      if (s.str("system", "") == sys) it->second.second.push_back(s);
  }
  Records out;
  for (auto& [tag, p] : parts) {
    Value v = Value::object();
    v.set("systems", Value(std::move(p.second)));
    v.set("config", std::move(p.first));
    v.set("file", first.at(tag));
    out.emplace(tag, std::move(v));
  }
  return out;
}

std::vector<std::pair<std::string, const Value*>> in_file_order(
    const Records& runs) {
  std::vector<std::pair<std::string, const Value*>> out;
  for (const auto& [tag, r] : runs) out.emplace_back(tag, &r);
  const auto file = [](const std::pair<std::string, const Value*>& x) {
    return x.second->str("file", x.first + ".json");
  };
  std::stable_sort(out.begin(), out.end(), [&](const auto& a, const auto& b) {
    return file(a) < file(b);
  });
  return out;
}

bool duplicate_fit(const Records& main, const std::string& tag,
                   const std::vector<std::string>& tags) {
  const std::string s = tag + "-s";
  if (std::find(tags.begin(), tags.end(), s) == tags.end()) return false;
  std::array<std::vector<double>, 2> floors;
  int k = 0;
  for (const auto& t : {tag, s}) {
    for (const auto& sys : main.at(t).at("systems").items()) {
      const std::string name = sys.str("system", "");
      if (name == "ccbar" || name == "bbar")
        floors[k].push_back(number_or_nan(sys, "sigma_th_GeV"));
    }
    ++k;
  }
  for (std::size_t i = 0; i < std::min(floors[0].size(), floors[1].size());
       ++i) {
    const double a = floors[0][i], b = floors[1][i];
    if (!(std::fabs(a - b) <= 1e-5 * std::max(std::fabs(a), std::fabs(b))))
      return false;
  }
  return true;
}

std::vector<Configuration> configurations() {
  std::vector<Configuration> out;
  const auto add = [&](std::string tag, std::vector<std::string> args) {
    out.push_back({std::move(tag), std::move(args)});
  };
  for (std::string m : {"A", "B"})
    for (std::string run : {"const", "gi", "frozen", "apt"})
      for (std::string c : {"off", "on"})
        for (std::string spin : {"none", "first", "smeared"})
          add(m + "-" + run + "-c" + c + "-" + spin,
              {"--model", m, "--running", run, "--c", c, "--spin", spin});
  for (std::string m : {"C", "D"})
    for (std::string run : {"const", "gi", "free"})
      for (std::string c : {"off", "on"})
        add(m + "-" + run + "-c" + c,
            {"--model", m, "--running", run, "--c", c});
  // screened models with the screening mass fitted
  for (std::string run : {"const", "gi", "frozen", "apt"})
    for (std::string spin : {"first", "smeared"})
      add("B-" + run + "-coff-" + spin + "-fitmu",
          {"--model", "B", "--running", run, "--spin", spin, "--fit-mu-s"});
  for (std::string run : {"const", "gi", "free"})
    add("D-" + run + "-coff-fitmu",
        {"--model", "D", "--running", run, "--fit-mu-s"});
  // modified GI: sigma0 at its lower bound, the slope s fitted instead
  const std::size_t n = out.size();
  for (std::size_t i = 0; i < n; ++i) {
    const Configuration c = out[i];
    if ((c.tag[0] == 'C' || c.tag[0] == 'D') &&
        c.tag.find("-coff") != std::string::npos) {
      auto args = c.args;
      args.insert(args.end(), {"--fix", "sigma0=0.1", "--free", "s"});
      add(c.tag + "-s", std::move(args));
    }
  }
  return out;
}

std::string label_of(const std::string& tag) {
  const auto p = split(tag, '-');
  if (p.size() < 2) return tag;
  const std::string& model = p[0];
  std::string run = p[1];
  if (run == "gi")
    run = "GI run";
  else if (run == "apt")
    run = "APT";
  else if (run == "free")
    run = "free run";
  const auto has = [&](const char* w) {
    return std::find(p.begin(), p.end(), w) != p.end();
  };
  std::string s = model + " " + run;
  if (has("con")) s += " +c";
  for (const char* spin : {"none", "smeared"})
    if (has(spin)) s += std::string(" ") + spin;
  if (has("fitmu")) s += " fit mu_s";
  if (p.back() == "s" && (model == "C" || model == "D")) s += " (s free)";
  return s;
}

std::vector<std::string> physical_set(const Records& main) {
  std::vector<std::string> out;
  for (const auto& c : configurations()) {
    const auto it = main.find(c.tag);
    if (it == main.end()) continue;
    const Value& cfg = it->second.at("config");
    double worst = -1;
    for (const auto& s : it->second.at("systems").items()) {
      const std::string name = s.str("system", "");
      if (name == "ccbar" || name == "bbar")
        worst = std::max(worst, condition_of(s));
    }
    if (!truthy(cfg, "c_free") && cfg.str("spin", "") != "none" && worst >= 0 &&
        worst < 1e10)
      out.push_back(c.tag);
  }
  std::vector<std::string> kept;
  for (const auto& t : out)
    if (!duplicate_fit(main, t, out)) kept.push_back(t);
  return kept;
}

std::array<double, 2> pooled_floors(const Records& main,
                                    const std::vector<std::string>& tags) {
  std::array<double, 2> out{};
  for (int k = 0; k < 2; ++k) {
    std::vector<Block> blocks;
    double nu = 0;
    for (const auto& t : tags) {
      const Value* s = system_of(main.at(t), kSystems[k]);
      Block b;
      if (!s || !s->find("V_exp_GeV2") ||
          !block_of(
              *s,
              [](const Value& x) {
                return number_or_nan(x, "model_GeV") -
                       number_or_nan(x, "pdg_GeV");
              },
              b))
        continue;
      nu += b.nu;
      blocks.push_back(std::move(b));
    }
    if (blocks.size() < 10)
      throw std::runtime_error(std::string("pooled floor (") + kSystems[k] +
                               "): fewer than 10 models");
    out[k] = 1e3 * solve_floor(blocks, nu);
  }
  return out;
}

std::array<Floor, 2> apriori_floors(const Records& main,
                                    const std::vector<std::string>& tags) {
  std::array<Floor, 2> out{};
  for (int k = 0; k < 2; ++k) {
    std::vector<Block> blocks;
    int nu = 0;
    for (const auto& t : tags) {
      if (t.empty() || (t[0] != 'A' && t[0] != 'B')) continue;
      const Value* s = system_of(main.at(t), kSystems[k]);
      Block b;
      if (!s ||
          !block_of(
              *s, [](const Value& x) { return number_or_nan(x, "trunc_GeV"); },
              b))
        continue;
      nu += b.nu;
      blocks.push_back(std::move(b));
    }
    if (blocks.size() < 10)
      throw std::runtime_error(
          std::string("a-priori floor (") + kSystems[k] +
          "): fewer than 10 models with a truncation test");
    out[k] = {1e3 * solve_floor(blocks, nu),
              1e3 * solve_floor(blocks, chi2_quantile(0.84, nu)),
              1e3 * solve_floor(blocks, chi2_quantile(0.16, nu))};
  }
  return out;
}

std::string to_csv(const std::vector<Value>& rows, int digits) {
  const std::string number = "%." + std::to_string(digits) + "g";
  std::vector<std::string> keys;
  for (const auto& r : rows)
    for (const auto& [k, v] : r.members())
      if (std::find(keys.begin(), keys.end(), k) == keys.end())
        keys.push_back(k);
  std::string out;
  for (std::size_t i = 0; i < keys.size(); ++i)
    out += (i ? "," : "") + csv_field(keys[i]);
  out += "\r\n";
  for (const auto& r : rows) {
    for (std::size_t i = 0; i < keys.size(); ++i) {
      const Value* v = r.find(keys[i]);
      out += (i ? "," : "") +
             (v ? csv_field(cell(*v, number.c_str())) : std::string());
    }
    out += "\r\n";
  }
  return out;
}

std::vector<Value> read_csv(const std::string& path) {
  std::ifstream f(path, std::ios::binary);
  if (!f) throw std::runtime_error("cannot read " + path);
  std::stringstream text;
  text << f.rdbuf();
  const std::string s = text.str();
  std::vector<std::vector<std::string>> lines(1, std::vector<std::string>(1));
  bool quoted = false;
  for (std::size_t i = 0; i < s.size(); ++i) {
    const char c = s[i];
    std::string& field = lines.back().back();
    if (quoted) {
      if (c != '"')
        field += c;
      else if (i + 1 < s.size() && s[i + 1] == '"')
        field += s[++i];
      else
        quoted = false;
    } else if (c == '"') {
      quoted = true;
    } else if (c == ',') {
      lines.back().emplace_back();
    } else if (c == '\n') {
      lines.emplace_back(1);
    } else if (c != '\r') {
      field += c;
    }
  }
  if (lines.back() == std::vector<std::string>(1)) lines.pop_back();
  std::vector<Value> out;
  for (std::size_t i = 1; i < lines.size(); ++i) {
    if (lines[i].size() != lines[0].size())
      throw std::runtime_error(path + ": line " + std::to_string(i + 1) +
                               " has a different number of fields");
    Value row = Value::object();
    for (std::size_t k = 0; k < lines[0].size(); ++k)
      row.set(lines[0][k], lines[i][k]);
    out.push_back(std::move(row));
  }
  return out;
}

}  // namespace qgem::analysis
