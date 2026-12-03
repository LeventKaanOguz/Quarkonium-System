#include "analysis/tables.hpp"

#include <Eigen/Eigenvalues>
#include <algorithm>
#include <cmath>
#include <functional>
#include <limits>
#include <map>
#include <set>
#include <stdexcept>
#include <tuple>

#include "analysis/markdown.hpp"
#include "analysis/selection.hpp"
#include "analysis/statistics.hpp"
#include "analysis/sweeps.hpp"
#include "stats/stats.hpp"

namespace qgem::analysis {

using api::Value;

namespace {
constexpr double kNaN = std::numeric_limits<double>::quiet_NaN();
constexpr double kInf = std::numeric_limits<double>::infinity();

double d(const Value& v, const std::string& key) {
  return number_or_nan(v, key);
}

const Value& analysis_of(const Value& s) { return s.at("analysis"); }

/// The member, or null if absent.
Value copy(const Value& v, const std::string& key) {
  const Value* x = v.find(key);
  return x ? *x : Value();
}
Value copy_or_nan(const Value& v, const std::string& key) {
  const Value* x = v.find(key);
  return x ? *x : Value(kNaN);
}
double number_of(const Value& v) {
  return v.type() == Value::Type::Number ? v.number() : kNaN;
}

std::vector<double> list_of(const Value& v, const std::string& key) {
  const Value* x = v.find(key);
  return x && x->type() == Value::Type::Array ? numbers_of(*x)
                                              : std::vector<double>{};
}

Vec to_vec(const std::vector<double>& x) {
  return Eigen::Map<const Vec>(x.data(), static_cast<Eigen::Index>(x.size()));
}

std::vector<std::string> names_of(const Value& analysis) {
  std::vector<std::string> out;
  for (const auto& n : analysis.at("names").items()) out.push_back(n.str());
  return out;
}

Value row_of(const std::string& tag) {
  Value r = Value::object();
  r.set("tag", tag).set("label", label_of(tag));
  return r;
}

std::vector<double> residuals_mev(const Value& s, bool fitted) {
  std::vector<double> out;
  for (const auto& x : s.at("states").items())
    if (truthy(x, "in_fit") == fitted)
      out.push_back(1e3 * (d(x, "model_GeV") - d(x, "pdg_GeV")));
  return out;
}

// the condition number of the Fisher matrix; absent, null or zero: infinite
double condition(const Value& analysis) {
  const double c = d(analysis, "condition");
  return std::isfinite(c) && c != 0 ? c : kInf;
}

double chi2_tail(double x, int k) {
  return k > 0 ? chi2_sf(std::max(x, 0.0), k) : kNaN;
}

// B_c of a record minus the PDG mass (MeV)
double bc_offset(const Value& run) {
  const Value* bc = system_of(run, "bc");
  if (!bc) return kNaN;
  const Value& x = bc->at("states").items().at(0);
  const double m = d(x, "model_GeV");
  return std::isfinite(m) ? 1e3 * (m - d(x, "pdg_GeV")) : kNaN;
}

// the root of a decreasing f with f(0) > 0
double decreasing_root(const std::function<double(double)>& f) {
  double hi = 1.0;
  while (f(hi) > 0) {
    hi *= 2;
    if (hi > 1e12) throw std::runtime_error("floor scale: no root");
  }
  double lo = 0.0;
  for (int i = 0; i < 200; ++i) {
    const double mid = 0.5 * (lo + hi);
    if (mid <= lo || mid >= hi) break;
    (f(mid) > 0 ? lo : hi) = mid;
  }
  return 0.5 * (lo + hi);
}

double mean_of(const std::vector<double>& x) {
  if (x.empty()) return kNaN;
  double s = 0;
  for (double v : x) s += v;
  return s / x.size();
}

double sum_of(const std::vector<double>& x) {
  double s = 0;
  for (double v : x) s += v;
  return s;
}

double sample_sd(const std::vector<double>& x) {
  const double m = mean_of(x);
  double s = 0;
  for (double v : x) s += (v - m) * (v - m);
  return std::sqrt(s / (x.size() - 1));
}

std::vector<double> column(const Rows& rows, const std::string& key) {
  std::vector<double> out;
  for (const auto& r : rows) out.push_back(cell_number(r, key));
  return out;
}

}  // namespace

const Value& need_system(const Value& record, std::string_view name) {
  const std::string key(name);
  const Value* s = system_of(record, key);
  if (!s) throw std::runtime_error("a record has no system " + key);
  return *s;
}
const Value* find_run(const Records& runs, const std::string& tag) {
  const auto it = runs.find(tag);
  return it == runs.end() ? nullptr : &it->second;
}
const Value& need_run(const Records& runs, std::string_view tag) {
  const std::string key(tag);
  const Value* r = find_run(runs, key);
  if (!r) throw std::runtime_error("a sweep has no run " + key);
  return *r;
}
std::vector<double> numbers_of(const Value& array) {
  std::vector<double> out;
  for (const auto& x : array.items()) out.push_back(number_of(x));
  return out;
}
Mat matrix_of(const Value& array) {
  const auto n = static_cast<Eigen::Index>(array.items().size());
  Mat m(n, n);
  for (Eigen::Index i = 0; i < n; ++i) {
    const auto row = numbers_of(array.items()[i]);
    if (static_cast<Eigen::Index>(row.size()) != n)
      throw std::invalid_argument("records: a matrix is not square");
    m.row(i) = to_vec(row).transpose();
  }
  return m;
}
int name_index(const Value& analysis, const std::string& name) {
  const auto names = names_of(analysis);
  const auto it = std::find(names.begin(), names.end(), name);
  return it == names.end() ? -1 : static_cast<int>(it - names.begin());
}

Rows summarize(const Records& runs) {
  Rows rows;
  for (const auto& [tag, rp] : in_file_order(runs)) {
    const Value& r = *rp;
    const Value& cfg = r.at("config");
    Value row = row_of(tag);
    for (const char* k : {"model", "running", "c_free", "spin", "fit_mu_s"})
      row.set(k, cfg.at(k));
    bool ok = true;
    double cond_max = -kInf;
    for (const std::string sys : kSystems) {
      const Value* s = system_of(r, sys);
      if (!s || !s->find("sigma_th_GeV")) {
        ok = false;
        break;
      }
      const Value& an = analysis_of(*s);
      const auto miss = list_of(an, "loo_exact_miss_GeV");
      const auto ci = list_of(an, "sigma_th_ci68_GeV");
      const auto starts = list_of(an, "multistart_scores");
      row.set(sys + "_floor", 1e3 * d(*s, "sigma_th_GeV"));
      row.set(sys + "_floor_lo", 1e3 * (ci.empty() ? kNaN : ci[0]));
      row.set(sys + "_floor_hi", 1e3 * (ci.size() < 2 ? kNaN : ci[1]));
      row.set(sys + "_chi2", copy(*s, "chi2"));
      row.set(sys + "_N", copy(*s, "n_data"));
      row.set(sys + "_p", copy(*s, "n_free"));
      const Value* c = an.find("condition");
      const double cond = c && !c->is_null() ? c->number() : kInf;
      cond_max = std::max(cond_max, cond);
      row.set(sys + "_cond", cond);
      row.set(sys + "_conv",
              an.find("converged") ? an.at("converged") : Value(0));
      row.set(sys + "_fit_rms", rms(residuals_mev(*s, true)));
      row.set(sys + "_loo_rms", miss.empty() ? kNaN : 1e3 * rms(miss));
      int failed = 0;
      for (double m : miss) failed += std::isnan(m);
      row.set(sys + "_loo_fail", failed);
      row.set(sys + "_pred_rms", rms(residuals_mev(*s, false)));
      row.set(sys + "_start0", starts.empty() ? kNaN : 1e3 * starts[0]);
      row.set(sys + "_best_start",
              an.find("multistart_best") ? an.at("multistart_best") : Value(0));
    }
    if (!ok) continue;
    // with c free the B_c is not a prediction: c is degenerate with m_Q
    row.set("bc_diff", truthy(row, "c_free") ? kNaN : bc_offset(r));
    row.set("degenerate", cond_max > 1e10 ? 1 : 0);
    row.set("score", std::hypot(cell_number(row, "ccbar_floor"),
                                cell_number(row, "bbar_floor")));
    rows.push_back(std::move(row));
  }
  std::stable_sort(rows.begin(), rows.end(),
                   [](const Value& a, const Value& b) {
                     return cell_number(a, "score") < cell_number(b, "score");
                   });
  return rows;
}

Tags physical_tags(const Rows& rows, const Records& main) {
  Tags tags, kept;
  for (const auto& r : rows)
    if (!truthy(r, "degenerate") && r.str("spin", "") != "none" &&
        !truthy(r, "c_free"))
      tags.push_back(r.str("tag", ""));
  for (const auto& t : tags)
    if (!duplicate_fit(main, t, tags)) kept.push_back(t);
  return kept;
}

Rows overfitting_rows(const Records& main, const Records& cv,
                      const Tags& tags) {
  Rows out;
  for (const auto& t : tags) {
    const Value& r = need_run(main, t);
    Value row = row_of(t);
    for (const std::string sys : kSystems) {
      const Value& s = need_system(r, sys);
      const Value& an = analysis_of(s);
      std::vector<double> h, miss, lmo;
      for (double x : list_of(an, "leverage"))
        if (!std::isnan(x)) h.push_back(x);
      for (double m : list_of(an, "loo_exact_miss_GeV"))
        if (!std::isnan(m)) miss.push_back(1e3 * m);
      const double n = d(s, "n_data"), p = d(s, "n_free");
      const double fit = rms(residuals_mev(s, true));
      const double loo = miss.empty() ? kNaN : rms(miss);
      const double inflation = fit > 0 ? loo / fit : kNaN;
      double expected = kNaN;
      if (!h.empty() && n > p) {
        double sum = 0;
        for (double x : h)
          if (x < 1) sum += 1 / (1 - x);
        expected = std::sqrt(sum / (n - p));
      }
      row.set(sys + "_fit_rms", fit);
      row.set(sys + "_loo_rms", loo);
      row.set(sys + "_inflation", inflation);
      row.set(sys + "_inflation_expected", expected);
      row.set(sys + "_inflation_ratio", expected != 0 && std::isfinite(expected)
                                            ? inflation / expected
                                            : kNaN);
      row.set(sys + "_eff_dof", h.empty() ? kNaN : sum_of(h));
      if (const Value* c = find_run(cv, t))
        if (const Value* groups = analysis_of(need_system(*c, sys)).find("lmo"))
          for (const auto& g : groups->items())
            for (double m : list_of(g, "miss_GeV"))
              if (!std::isnan(m)) lmo.push_back(1e3 * m);
      row.set(sys + "_lmo_rms", lmo.empty() ? kNaN : rms(lmo));
    }
    out.push_back(std::move(row));
  }
  return out;
}

Rows identifiability_rows(const Records& main, const Rows& summary) {
  Rows out;
  for (const auto& r : summary) {
    if (!truthy(r, "degenerate")) continue;
    for (const std::string sys : kSystems) {
      const Value& an =
          analysis_of(need_system(need_run(main, r.str("tag", "")), sys));
      if (condition(an) < 1e10) continue;
      const auto v = list_of(an, "value"), sg = list_of(an, "sigma");
      const auto names = names_of(an);
      const auto n = static_cast<Eigen::Index>(v.size());
      Vec rel(n);
      for (Eigen::Index k = 0; k < n; ++k)
        rel(k) = std::fabs(v[k]) < 1e-9 || names[k] == "c"
                     ? sg[k]
                     : sg[k] / std::fabs(v[k]);
      Value row = Value::object();
      row.set("label", r.at("label")).set("system", sys);
      Mat C;
      if (rel.allFinite())
        C = (rel * rel.transpose()).cwiseProduct(matrix_of(an.at("corr")));
      if (!rel.allFinite() || !C.allFinite()) {
        row.set("combination", "covariance not finite").set("rel_sigma", kInf);
        out.push_back(std::move(row));
        continue;
      }
      const Eigen::SelfAdjointEigenSolver<Mat> es(C);
      Vec e = es.eigenvectors().col(n - 1);
      Eigen::Index largest = 0;
      e.cwiseAbs().maxCoeff(&largest);
      e /= e(largest);  // the sign: the largest component is +1
      std::string text;
      for (Eigen::Index k = 0; k < n; ++k)
        if (std::fabs(e(k)) > 0.1)
          text += (text.empty() ? "" : " ") + num("%+.2f", e(k)) + "\xc2\xb7" +
                  names[k];
      row.set("combination", text)
          .set("rel_sigma", std::sqrt(std::max(es.eigenvalues()(n - 1), 0.0)));
      out.push_back(std::move(row));
    }
  }
  return out;
}

Rows universality_rows(const Records& main, const Tags& tags) {
  Rows out;
  for (const auto& t : tags) {
    const Value& a = analysis_of(need_system(need_run(main, t), "ccbar"));
    const Value& b = analysis_of(need_system(need_run(main, t), "bbar"));
    Value row = row_of(t);
    const auto names = names_of(a);
    for (std::size_t i = 0; i < names.size(); ++i) {
      const std::string& n = names[i];
      const int j = name_index(b, n);
      if (n == "m1" || j < 0) continue;
      const double va = list_of(a, "value")[i], vb = list_of(b, "value")[j];
      const double e =
          std::hypot(list_of(a, "sigma")[i], list_of(b, "sigma")[j]);
      row.set(n + "_c", va)
          .set(n + "_b", vb)
          .set(n + "_z", e > 0 ? (va - vb) / e : kNaN);
    }
    out.push_back(std::move(row));
  }
  return out;
}

Rows residual_structure_rows(const Records& main, const Tags& tags) {
  Rows out;
  for (const auto& t : tags) {
    Value row = row_of(t);
    std::vector<double> pulls;
    for (const std::string sys : kSystems) {
      std::vector<const Value*> states;
      for (const auto& x :
           need_system(need_run(main, t), sys).at("states").items())
        states.push_back(&x);
      std::stable_sort(states.begin(), states.end(),
                       [](const Value* a, const Value* b) {
                         return d(*a, "pdg_GeV") < d(*b, "pdg_GeV");
                       });
      std::vector<double> fit, all;
      for (const Value* x : states) {
        const double r = d(*x, "model_GeV") - d(*x, "pdg_GeV");
        all.push_back(r);
        if (truthy(*x, "in_fit")) {
          fit.push_back(r);
          if (std::isfinite(d(*x, "pull"))) pulls.push_back(d(*x, "pull"));
        }
      }
      const RunsTest f = runs_test(fit);
      row.set(sys + "_runs_p", f.p).set(sys + "_runs", f.runs);
      row.set(sys + "_runs_all_p", runs_test(all).p);
    }
    row.set("pull_normal_p", shapiro_wilk_p(pulls)).set("pull_rms", rms(pulls));
    out.push_back(std::move(row));
  }
  return out;
}

Rows cv_rows(const Records& cv, const Tags& tags) {
  Rows out;
  for (const auto& t : tags) {
    const Value* r = find_run(cv, t);
    if (!r) continue;
    Value row = row_of(t);
    for (const std::string sys : kSystems) {
      const Value* kf = analysis_of(need_system(*r, sys)).find("kfold");
      const auto get = [&](const char* key) {
        const double v = kf && !kf->is_null() ? d(*kf, key) : kNaN;
        return 1e3 * (v != 0 ? v : kNaN);
      };
      row.set(sys + "_kf_train", get("train_rms_GeV"));
      row.set(sys + "_kf_test", get("test_rms_GeV"));
      row.set(sys + "_kf_median", get("test_median_GeV"));
    }
    out.push_back(std::move(row));
  }
  return out;
}

Rows bgrid_rows(const Records& bgrid) {
  Rows rows;
  for (const auto& [key, rp] : in_file_order(bgrid)) {
    const auto at = key.find("-r"), second = key.find("-R");
    if (at == std::string::npos || second == std::string::npos)
      throw std::runtime_error("basis grid: run name " + key);
    const std::string tag = key.substr(0, at);
    const double r1 = std::stod(key.substr(at + 2, second - at - 2));
    const double rmax = std::stod(key.substr(second + 2));
    for (const std::string sys : kSystems) {
      const Value* s = system_of(*rp, sys);
      if (!s || !s->find("sigma_th_GeV")) continue;
      double largest = -kInf;
      for (const auto& x : s->at("states").items())
        largest = std::max(largest, d(x, "sigma_num_GeV"));
      Value row = row_of(tag);
      row.set("system", sys).set("r1", r1).set("rmax", rmax);
      row.set("floor", 1e3 * d(*s, "sigma_th_GeV"));
      row.set("trace", copy_or_nan(analysis_of(*s), "basis_trace_GeV"));
      row.set("num_all", 1e3 * largest);
      rows.push_back(std::move(row));
    }
  }
  for (auto& r : rows) {
    double lowest = kInf;
    for (const auto& o : rows)
      if (o.str("tag", "") == r.str("tag", "") &&
          o.str("system", "") == r.str("system", "") &&
          std::isfinite(cell_number(o, "trace")))
        lowest = std::min(lowest, cell_number(o, "trace"));
    if (!std::isfinite(lowest)) lowest = kNaN;
    r.set("trace_excess_MeV", 1e3 * (cell_number(r, "trace") - lowest));
  }
  return rows;
}

Rows floor_analysis(const Records& runs) {
  Rows rows;
  const char* summed[] = {"aic", "aicc", "bic", "lnz", "lnz2"};
  for (const auto& [tag, rp] : in_file_order(runs)) {
    Value row = row_of(tag);
    bool ok = true;
    for (const std::string sys : kSystems) {
      const Value* s = system_of(*rp, sys);
      if (!s || !s->find("chi2")) {
        ok = false;
        break;
      }
      const int n = s->at("n_data").integer(), p = s->at("n_free").integer();
      const double chi2 = d(*s, "chi2");
      const Value& an = analysis_of(*s);
      double lnz = kNaN, lnz2 = kNaN;
      if (condition(an) < 1e10) {
        const auto names = names_of(an);
        const Vec v = to_vec(list_of(an, "value")),
                  e = to_vec(list_of(an, "sigma"));
        const Mat c = matrix_of(an.at("corr"));
        lnz = laplace_log_evidence(chi2, names, v, e, c);
        lnz2 = laplace_log_evidence(chi2, names, v, e, c, 2.0, 2.0);
      }
      row.set(sys + "_chi2", chi2).set(sys + "_p", p).set(sys + "_N", n);
      row.set(sys + "_gof_p", chi2_tail(chi2, n - p));
      row.set(sys + "_aic", aic(chi2, p));
      row.set(sys + "_aicc", aicc(chi2, p, n));
      row.set(sys + "_bic", bic(chi2, p, n));
      row.set(sys + "_lnz", lnz).set(sys + "_lnz2", lnz2);
    }
    if (!ok) continue;
    for (const std::string k : summed)
      row.set(k,
              cell_number(row, "ccbar_" + k) + cell_number(row, "bbar_" + k));
    rows.push_back(std::move(row));
  }
  std::stable_sort(rows.begin(), rows.end(),
                   [](const Value& a, const Value& b) {
                     return cell_number(a, "aicc") < cell_number(b, "aicc");
                   });
  if (rows.empty()) return rows;
  const std::pair<const char*, const char*> weights[] = {
      {"aic", "akaike_weight"},
      {"aicc", "aicc_weight"},
      {"bic", "bic_weight"},
      {"lnz", "evidence_weight"},
      {"lnz2", "evidence2_weight"}};
  for (const auto& [key, name] : weights) {
    const Vec x = to_vec(column(rows, key));
    const Vec w = std::string(key).starts_with("lnz") ? evidence_weights(x)
                                                      : ic_weights(x);
    for (std::size_t i = 0; i < rows.size(); ++i)
      rows[i].set(name, w(static_cast<Eigen::Index>(i)));
  }
  return rows;
}

Rows nested_tests(const Rows& floor_rows) {
  std::map<std::string, const Value*> by;
  for (const auto& r : floor_rows) by[r.str("tag", "")] = &r;
  struct Pair {
    std::string null, alt, what;
    bool boundary;
  };
  std::vector<Pair> pairs;
  for (const auto& r : floor_rows) {
    const std::string t = r.str("tag", "");
    for (const auto& null : nested_nulls(t)) {
      const auto has = [](const std::string& tag, const char* part) {
        return ("-" + tag + "-").find(std::string("-") + part + "-") !=
               std::string::npos;
      };
      if (has(t, "con") && has(null, "coff"))
        pairs.push_back({null, t, "c free", false});
      else if (t.ends_with("-fitmu") && (null[0] == 'A' || null[0] == 'C'))
        // mu_s -> 0 is the unscreened model, on the boundary
        pairs.push_back({null, t, "screening mass fitted (vs none)", true});
      else if (t.ends_with("-fitmu"))
        pairs.push_back({null, t, "screening mass fitted (vs fixed)", false});
      else
        pairs.push_back({null, t, "free GI amplitudes", false});
    }
  }
  Rows out;
  for (const auto& p : pairs) {
    if (!by.count(p.null) || !by.count(p.alt)) continue;
    for (const std::string sys : kSystems) {
      const Value &a = *by[p.null], &b = *by[p.alt];
      const int dp = static_cast<int>(cell_number(b, sys + "_p") -
                                      cell_number(a, sys + "_p"));
      const double dc =
          cell_number(a, sys + "_chi2") - cell_number(b, sys + "_chi2");
      if (dp <= 0) continue;
      // Wilks; Chernoff: half of it when the null value is on the boundary
      const double pv = chi2_tail(dc, dp) * (p.boundary ? 0.5 : 1.0);
      Value row = Value::object();
      row.set("null", label_of(p.null)).set("alt", label_of(p.alt));
      row.set("system", sys).set("test", p.what).set("dchi2", dc).set("dp", dp);
      row.set("p_value", pv);
      row.set("verdict", dc < -0.01  ? "fit missed nested minimum"
                         : pv < 0.05 ? "extension significant (p < 0.05)"
                                     : "not significant");
      out.push_back(std::move(row));
    }
  }
  if (!out.empty()) {
    const Vec pv = to_vec(column(out, "p_value"));
    const Vec h = holm(pv), b = benjamini_hochberg(pv);
    for (std::size_t i = 0; i < out.size(); ++i)
      out[i]
          .set("p_holm", h(static_cast<Eigen::Index>(i)))
          .set("p_bh", b(static_cast<Eigen::Index>(i)));
  }
  return out;
}

Rows minuit_analysis(const Records& main, const Records& lm,
                     const Records& minuit) {
  Rows rows;
  for (const auto& [tag, rp] : in_file_order(minuit)) {
    const Value* m_run = find_run(main, tag);
    const Value* l_run = find_run(lm, tag);
    if (!m_run || !l_run) continue;
    for (const std::string sys : kSystems) {
      const Value* s = system_of(*rp, sys);
      const Value* m = system_of(*m_run, sys);
      const Value* l = system_of(*l_run, sys);
      if (!s || !m || !l || !s->find("sigma_th_GeV") ||
          !m->find("sigma_th_GeV") || !l->find("sigma_th_GeV"))
        continue;
      const Value& an = analysis_of(*s);
      const Value* cc = an.find("cross_check");
      const Value none = Value::object();
      const Value& c = cc ? *cc : none;
      const auto starts = list_of(analysis_of(*l), "multistart_scores");
      const double lm0 = starts.empty() ? kNaN : starts[0];
      const double lmb = 1e3 * d(*l, "sigma_th_GeV");
      const double mnf = 1e3 * d(*s, "sigma_th_GeV");
      const double fin = 1e3 * d(*m, "sigma_th_GeV");
      const auto lo = list_of(c, "minos_lo"), hi = list_of(c, "minos_hi");
      double asym = kNaN;
      for (std::size_t i = 0; i < std::min(lo.size(), hi.size()); ++i) {
        if (std::isnan(lo[i]) || std::isnan(hi[i]) || !(hi[i] - lo[i] > 0))
          continue;
        const double a = std::fabs(hi[i] + lo[i]) / (hi[i] - lo[i]);
        if (std::isnan(asym) || a > asym) asym = a;
      }
      Value row = row_of(tag);
      row.set("system", sys);
      row.set("lm_single_floor",
              std::isfinite(lm0) && lm0 != 0 ? 1e3 * lm0 : kNaN);
      row.set("lm_multistart_floor", lmb).set("minuit_floor", mnf);
      row.set("final_floor", fin);
      row.set("lm_ms_excess", lmb / fin - 1)
          .set("minuit_excess", mnf / fin - 1);
      row.set("minuit_valid", c.find("valid") ? c.at("valid") : Value(0));
      row.set("minuit_edm", copy_or_nan(c, "edm"));
      row.set("dchi2_restart", copy_or_nan(c, "dchi2_vs_lm"));
      row.set("max_minos_asym", asym);
      rows.push_back(std::move(row));
    }
  }
  return rows;
}

Rows error_methods(const Records& stats, const Records& minuit) {
  Rows rows;
  const Value none = Value::object();
  for (const auto& [tag, rp] : in_file_order(stats)) {
    for (const std::string sys : kSystems) {
      const Value* s = system_of(*rp, sys);
      if (!s || !s->find("analysis")) continue;
      const Value& an = analysis_of(*s);
      const auto member = [&](const Value& v, const char* key) -> const Value& {
        const Value* x = v.find(key);
        return x && !x->is_null() ? *x : none;
      };
      const Value& boot = member(an, "bootstrap");
      const Value& bs = member(boot, "summary");
      const Value& mcmc = member(an, "mcmc");
      const Value& mc = member(mcmc, "summary");
      // Minos errors belong to the minimum Minuit2 found: they are listed only
      // if that is the minimum of the fit (floors within 5 %).
      const Value* cc = nullptr;
      bool same_minimum = false;
      if (const Value* m = find_run(minuit, tag))
        if (const Value* sm = system_of(*m, sys)) {
          cc = analysis_of(*sm).find("cross_check");
          const double ratio = number_or_nan(*sm, "sigma_th_GeV") /
                               number_or_nan(*s, "sigma_th_GeV");
          same_minimum = !(std::fabs(ratio - 1) > 0.05);
        }
      const bool valid = cc && truthy(*cc, "valid") && same_minimum;
      const auto names = names_of(an);
      const auto jack = list_of(an, "jackknife_sigma");
      const auto boot_sd = list_of(bs, "std"), mc_sd = list_of(mc, "std");
      const auto rhat = list_of(mcmc, "rhat");
      for (std::size_t k = 0; k < names.size(); ++k) {
        const auto at = [&](const std::vector<double>& x) {
          return k < x.size() ? x[k] : kNaN;
        };
        Value row = row_of(tag);
        row.set("system", sys).set("param", names[k]);
        row.set("value", an.at("value").items()[k]);
        row.set("linear", an.at("sigma").items()[k]);
        row.set("minos_lo",
                valid ? cc->at("minos_lo").items()[k] : Value(kNaN));
        row.set("minos_hi",
                valid ? cc->at("minos_hi").items()[k] : Value(kNaN));
        const double b = at(boot_sd);
        row.set("bootstrap", std::isfinite(b) && b != 0 ? b : kNaN);
        row.set("bootstrap_failed",
                boot.members().empty() || !boot.find("failed")
                    ? Value(0)
                    : boot.at("failed"));
        row.set("mcmc", mc.find("std") ? mc.at("std").items()[k] : Value(kNaN));
        row.set("mcmc_rhat",
                mcmc.find("rhat") ? mcmc.at("rhat").items()[k] : Value(kNaN));
        row.set("jackknife", at(jack));
        rows.push_back(std::move(row));
      }
    }
  }
  return rows;
}

Rows nested_rows(const Records& nested) {
  Rows out;
  for (const auto& [tag, rp] : in_file_order(nested)) {
    for (const std::string sys : kSystems) {
      const Value* s = system_of(*rp, sys);
      if (!s) continue;
      const Value* nj = analysis_of(*s).find("nested");
      if (!nj || nj->is_null()) continue;
      Value row = row_of(tag);
      row.set("system", sys).set("chosen", nj->at("chosen"));
      row.set("gap_MeV", 1e3 * d(*nj, "gap_to_largest_GeV"));
      row.set("rise_MeV", 1e3 * d(*nj, "max_increase_GeV"));
      const auto n = list_of(*nj, "n"), change = list_of(*nj, "max_change_GeV");
      const auto& worst = nj->at("worst").items();
      for (std::size_t i = 0;
           i + 1 < n.size() && i < change.size() && i < worst.size(); ++i) {
        const std::string size = std::to_string(static_cast<int>(n[i]));
        row.set("d" + size, 1e3 * change[i]).set("w" + size, worst[i]);
      }
      out.push_back(std::move(row));
    }
  }
  std::stable_sort(out.begin(), out.end(), [](const Value& a, const Value& b) {
    return std::pair(a.str("label", ""), a.str("system", "")) <
           std::pair(b.str("label", ""), b.str("system", ""));
  });
  return out;
}

std::array<double, 3> check_basis(
    const std::vector<std::pair<std::string, const Records*>>& sweeps) {
  std::vector<std::pair<std::array<double, 3>, std::set<std::string>>> seen;
  for (const auto& [name, runs] : sweeps)
    for (const auto& [tag, r] : *runs) {
      const Value* c = r.find("config");
      const Value none = Value::object();
      const Value& cfg = c ? *c : none;
      const auto get = [&](const char* k) {
        const double v = d(cfg, k);
        return std::isnan(v) ? -1.0 : v;
      };
      const std::array<double, 3> key{get("basis_n"), get("basis_r1"),
                                      get("basis_rmax")};
      auto it = std::find_if(seen.begin(), seen.end(),
                             [&](const auto& s) { return s.first == key; });
      if (it == seen.end()) it = seen.insert(seen.end(), {key, {}});
      it->second.insert(name);
    }
  if (seen.size() > 1) {
    std::string text = "mixed bases in the analysed sweeps:";
    for (const auto& [key, names] : seen) {
      text += " (" + num("%g", key[0]) + ", " + num("%g", key[1]) + ", " +
              num("%g", key[2]) + "):";
      for (const auto& n : names) text += " " + n;
      text += ";";
    }
    throw std::runtime_error(text);
  }
  if (seen.empty()) throw std::runtime_error("no runs to analyse");
  return seen.front().first;
}

std::vector<Point> held_out_points(const Value& run, const std::string& system,
                                   const std::string& kind) {
  const Value& s = need_system(run, system);
  const Value& an = analysis_of(s);
  const int nu = s.at("nu").integer();
  std::map<std::string, const Value*> state;
  std::vector<std::string> fitted;
  for (const auto& x : s.at("states").items()) {
    state[x.str("label", "")] = &x;
    if (truthy(x, "in_fit")) fitted.push_back(x.str("label", ""));
  }
  const auto point = [&](const std::string& label, double m, double th,
                         double sp, int nu_left) {
    const Value& x = *state.at(label);
    Point p{system, kind, label, m, kNaN, nu_left};
    if (!std::isnan(m) && !std::isnan(th) && !std::isnan(sp)) {
      const double w = x.number("floor_w", 1.0), e = d(x, "sigma_exp_GeV");
      p.sd = std::sqrt((th * w) * (th * w) + e * e + sp * sp);
    }
    return p;
  };
  std::vector<Point> out;
  if (kind == "loo") {
    const auto m = numbers_of(an.at("loo_exact_miss_GeV"));
    const auto th = numbers_of(an.at("loo_sigma_th_GeV"));
    const auto sp = numbers_of(an.at("loo_sigma_par_GeV"));
    const std::size_t n =
        std::min({fitted.size(), m.size(), th.size(), sp.size()});
    for (std::size_t i = 0; i < n; ++i)
      out.push_back(point(fitted[i], m[i], th[i], sp[i], nu - 1));
    return out;
  }
  if (const Value* groups = an.find("lmo"))
    for (const auto& g : groups->items()) {
      const auto& labels = g.at("labels").items();
      const auto m = numbers_of(g.at("miss_GeV"));
      const auto sp = numbers_of(g.at("sigma_par_GeV"));
      const std::size_t n = std::min({labels.size(), m.size(), sp.size()});
      for (std::size_t i = 0; i < n; ++i)
        out.push_back(point(labels[i].str(), m[i], d(g, "sigma_th_GeV"), sp[i],
                            nu - static_cast<int>(labels.size())));
    }
  return out;
}

std::vector<Point> scored(const std::vector<Point>& points) {
  std::vector<Point> out;
  for (Point p : points) {
    if (!std::isfinite(p.miss) || !std::isfinite(p.sd)) continue;
    p.t = p.miss / p.sd;
    p.logdens = log_predictive_density(Vec::Constant(1, p.miss),
                                       Vec::Constant(1, p.sd))(0);
    out.push_back(p);
  }
  return out;
}

namespace {

// {(kind, system, label): log predictive density}, in the order of insertion
using Key = std::tuple<std::string, std::string, std::string>;
using LogDensities = std::vector<std::pair<Key, double>>;

LogDensities log_densities(const Value* loo, const Value* lmo) {
  LogDensities out;
  std::map<Key, std::size_t> at;
  for (const auto& [kind, run] :
       {std::pair<std::string, const Value*>{"loo", loo}, {"lmo", lmo}}) {
    if (!run) continue;
    for (const std::string sys : kSystems)
      for (const auto& q : scored(held_out_points(*run, sys, kind))) {
        const Key k{kind, sys, q.label};
        const auto [it, fresh] = at.try_emplace(k, out.size());
        if (fresh)
          out.push_back({k, q.logdens});
        else
          out[it->second].second = q.logdens;
      }
  }
  return out;
}

struct Paired {
  double delta = kNaN, se = kNaN;
};
Paired from_differences(const std::vector<double>& x) {
  if (x.size() < 2) return {};
  return {sum_of(x), std::sqrt(static_cast<double>(x.size())) * sample_sd(x)};
}

std::map<Key, double> as_map(const LogDensities& x) {
  return {x.begin(), x.end()};
}

// the sum of b - a over the points both have, of one kind
Paired paired_by_kind(const LogDensities& a, const LogDensities& b,
                      const std::string& kind) {
  const auto m = as_map(b);
  std::vector<double> x;
  for (const auto& [k, v] : a)
    if (m.count(k) && std::get<0>(k) == kind) x.push_back(m.at(k) - v);
  return from_differences(x);
}

// one system, the LOO and LMO differences of a state summed first
Paired paired_by_state(const LogDensities& a, const LogDensities& b,
                       const std::string& system) {
  const auto m = as_map(b);
  std::vector<std::string> order;
  std::map<std::string, double> per;
  for (const auto& [k, v] : a) {
    if (!m.count(k) || std::get<1>(k) != system) continue;
    const std::string& label = std::get<2>(k);
    if (!per.count(label)) order.push_back(label);
    per[label] += m.at(k) - v;
  }
  std::vector<double> x;
  for (const auto& l : order) x.push_back(per[l]);
  return from_differences(x);
}

double expected_rms_t(const std::vector<Point>& points) {
  if (points.empty()) return kNaN;
  double s = 0;
  for (const auto& q : points) {
    if (q.nu_left <= 2) return kNaN;
    s += static_cast<double>(q.nu_left) / (q.nu_left - 2);
  }
  return std::sqrt(s / points.size());
}

std::vector<double> t_values(const std::vector<Point>& points) {
  std::vector<double> out;
  for (const auto& q : points) out.push_back(q.t);
  return out;
}

// pointwise LOO log densities, c cbar then b bbar; none if a point is missing
std::optional<std::vector<double>> loo_densities(const Value& run) {
  std::vector<double> out;
  for (const std::string sys : kSystems) {
    const auto points = held_out_points(run, sys, "loo");
    const auto sc = scored(points);
    if (sc.size() != points.size()) return std::nullopt;
    for (const auto& q : sc) out.push_back(q.logdens);
  }
  return out;
}

}  // namespace

Rows predictive_analysis(const Records& main, const Tags& tags) {
  Rows rows;
  std::vector<std::vector<double>> L;
  for (const auto& t : tags) {
    const auto ld = loo_densities(need_run(main, t));
    if (!ld) continue;
    std::size_t n_c = 0;
    for (const auto& x :
         need_system(need_run(main, t), "ccbar").at("states").items())
      n_c += truthy(x, "in_fit");
    n_c = std::min(n_c, ld->size());
    double c = 0, b = 0, all = 0;
    for (std::size_t i = 0; i < ld->size(); ++i) {
      (i < n_c ? c : b) += (*ld)[i];
      all += (*ld)[i];
    }
    Value row = row_of(t);
    row.set("elpd_ccbar", c).set("elpd_bbar", b).set("elpd", all);
    rows.push_back(std::move(row));
    L.push_back(*ld);
  }
  if (!rows.empty()) {
    const Vec pseudo = evidence_weights(to_vec(column(rows, "elpd")));
    Mat m(static_cast<Eigen::Index>(L.size()),
          static_cast<Eigen::Index>(L[0].size()));
    for (std::size_t i = 0; i < L.size(); ++i) {
      if (L[i].size() != L[0].size())
        throw std::runtime_error("predictive: models fit different states");
      m.row(static_cast<Eigen::Index>(i)) = to_vec(L[i]).transpose();
    }
    const Vec stack = stacking_weights(m);
    for (std::size_t i = 0; i < rows.size(); ++i)
      rows[i]
          .set("pseudo_bma_weight", pseudo(static_cast<Eigen::Index>(i)))
          .set("stacking_weight", stack(static_cast<Eigen::Index>(i)));
  }
  std::stable_sort(rows.begin(), rows.end(),
                   [](const Value& a, const Value& b) {
                     return cell_number(a, "elpd") > cell_number(b, "elpd");
                   });
  return rows;
}

Rows averaged_predictions(const Records& main,
                          const std::vector<WeightSet>& sets) {
  Tags tags;
  for (const auto& [t, w] : sets.at(0).weights) tags.push_back(t);
  const Value& ref = need_run(main, tags.at(0));
  Rows rows;
  for (const std::string sys : {"ccbar", "bbar", "bc"}) {
    const auto& states = need_system(ref, sys).at("states").items();
    for (std::size_t k = 0; k < states.size(); ++k) {
      const Value& x0 = states[k];
      if (truthy(x0, "in_fit")) continue;
      Value row = Value::object();
      row.set("system", sys).set("state", x0.at("label"));
      const double pdg = 1e3 * d(x0, "pdg_GeV");
      row.set("pdg", pdg);
      Vec values(static_cast<Eigen::Index>(tags.size())), sigmas(values.size());
      for (std::size_t i = 0; i < tags.size(); ++i) {
        const Value& r = need_run(main, tags[i]);
        const Value& x = need_system(r, sys).at("states").items().at(k);
        const double th =
            sys == "bc" ? 0.5 * (d(need_system(r, "ccbar"), "sigma_th_GeV") +
                                 d(need_system(r, "bbar"), "sigma_th_GeV"))
                        : d(need_system(r, sys), "sigma_th_GeV");
        const auto or_zero = [&](const char* key) {
          const double v = d(x, key);
          return std::isnan(v) ? 0.0 : v;
        };
        const auto n = static_cast<Eigen::Index>(i);
        values(n) = 1e3 * d(x, "model_GeV");
        sigmas(n) = 1e3 * std::hypot(th, or_zero("sigma_par_GeV"),
                                     or_zero("sigma_num_GeV"));
      }
      for (const auto& set : sets) {
        const std::map<std::string, double> w(set.weights.begin(),
                                              set.weights.end());
        Vec weights(values.size());
        for (std::size_t i = 0; i < tags.size(); ++i)
          weights(static_cast<Eigen::Index>(i)) =
              w.count(tags[i]) ? w.at(tags[i]) : 0.0;
        const Average a = model_average(values, sigmas, weights);
        row.set(set.name + "_mean", a.mean)
            .set(set.name + "_diff", a.mean - pdg);
        row.set(set.name + "_unc", a.unconditional)
            .set(set.name + "_spread", a.spread);
      }
      rows.push_back(std::move(row));
    }
  }
  return rows;
}

Agreement criteria_agreement(const std::vector<Criterion>& criteria) {
  std::vector<std::map<std::string, double>> scores;
  Agreement out;
  for (const auto& c : criteria) {
    out.names.push_back(c.name);
    scores.emplace_back(c.score.begin(), c.score.end());
  }
  if (scores.empty()) return out;
  for (const auto& [t, v] : scores[0])
    if (std::all_of(scores.begin(), scores.end(),
                    [&](const auto& s) { return s.count(t); }))
      out.used.push_back(t);
  const auto n = static_cast<Eigen::Index>(criteria.size());
  out.tau = Mat::Constant(n, n, kNaN);
  for (Eigen::Index i = 0; i < n; ++i)
    for (Eigen::Index j = 0; j < n; ++j) {
      std::vector<double> a, b;
      for (const auto& t : out.used) {
        a.push_back(scores[i].at(t));
        b.push_back(scores[j].at(t));
      }
      out.tau(i, j) = kendall_tau(a, b);
    }
  return out;
}

std::string ic_markdown(const Rows& floor_rows) {
  return md_table(floor_rows,
                  columns({"label", "ccbar_chi2", "bbar_chi2", "ccbar_gof_p",
                           "bbar_gof_p", "ccbar_p", "aic", "aicc", "bic", "lnz",
                           "akaike_weight", "aicc_weight", "bic_weight",
                           "evidence_weight"},
                          {"configuration", "χ² cc̄", "χ² bb̄", "p(χ²) cc̄",
                           "p(χ²) bb̄", "params", "AIC", "AICc", "BIC", "ln Z",
                           "w AIC", "w AICc", "w BIC", "w Z"},
                          {"", ".1f", ".1f", ".2f", ".2f", "d", ".1f", ".1f",
                           ".1f", ".1f", ".3f", ".3f", ".3f", ".3f"})) +
         "\n(sorted by AICc. At a fixed floor the variance is known, and for a "
         "linear Gaussian model AIC's 2p is then the exact optimism; AICc, "
         "derived for an estimated variance, over-penalises and is shown for "
         "reference. ln Z: Laplace evidence with flat priors over one decade "
         "per log-parameter and 1 GeV in c, up to a common constant; – = "
         "degenerate fit or posterior wider than the prior)\n\n";
}

std::string wilks_summary(const Rows& tests, const std::string& floor) {
  const int n = static_cast<int>(tests.size());
  int k = 0, kh = 0, kb = 0, miss = 0;
  for (const auto& t : tests) {
    k += cell_number(t, "p_value") < 0.05;
    kh += cell_number(t, "p_holm") < 0.05;
    kb += cell_number(t, "p_bh") < 0.05;
    miss += cell_number(t, "dchi2") < -0.01;
  }
  return "At the " + floor + " floor: " + std::to_string(n) + " tests, " +
         std::to_string(k) + " with p < 0.05 (≈ " + num("%.0f", 0.05 * n) +
         " expected by chance), " + std::to_string(kh) + " after Holm, " +
         std::to_string(kb) + " after Benjamini–Hochberg; " +
         std::to_string(miss) + " with Δχ² < 0.\n\n";
}

std::string error_summary(const Rows& error_rows) {
  std::string out =
      "| configuration | Minos | bootstrap | MCMC | jackknife | max R̂ "
      "|\n|---|---|---|---|---|---|\n";
  std::vector<std::string> order;
  std::map<std::string, std::vector<const Value*>> by;
  for (const auto& r : error_rows) {
    const std::string label = r.str("label", "");
    if (!by.count(label)) order.push_back(label);
    by[label].push_back(&r);
  }
  for (const auto& label : order) {
    std::string cells;
    for (const std::string key : {"minos", "bootstrap", "mcmc", "jackknife"}) {
      std::vector<double> v;
      for (const Value* r : by[label]) {
        const double linear = cell_number(*r, "linear");
        if (!(linear > 0)) continue;
        const double e = key == "minos" ? 0.5 * (cell_number(*r, "minos_hi") -
                                                 cell_number(*r, "minos_lo"))
                                        : cell_number(*r, key);
        if (std::isfinite(e / linear)) v.push_back(e / linear);
      }
      cells += cells.empty() ? "" : " | ";
      if (v.empty())
        cells += "–";
      else
        cells += num("%.2f", median(v)) + " [" +
                 num("%.2f", *std::min_element(v.begin(), v.end())) + ", " +
                 num("%.2f", *std::max_element(v.begin(), v.end())) + "]";
    }
    double rhat = -kInf;
    for (const Value* r : by[label])
      if (std::isfinite(cell_number(*r, "mcmc_rhat")))
        rhat = std::max(rhat, cell_number(*r, "mcmc_rhat"));
    out += "| " + label + " | " + cells + " | " +
           (std::isfinite(rhat) ? num("%.2f", rhat) : std::string("–")) +
           " |\n";
  }
  return "\nRatio to the linear error, median [min, max] over the parameters "
         "of "
         "both systems:\n\n" +
         out + "\n";
}

Rows gof_rows(const Records& main, const Records& floor0, const Tags& tags) {
  Rows out;
  for (const auto& t : tags) {
    for (const std::string sys : kSystems) {
      const Value& s = need_system(need_run(main, t), sys);
      const Value& an = analysis_of(s);
      const auto c68 = numbers_of(an.at("sigma_th_ci68_GeV"));
      const auto c95 = numbers_of(an.at("sigma_th_ci95_GeV"));
      Value row = row_of(t);
      row.set("system", sys).set("nu", s.at("nu"));
      row.set("chi2_pdg", an.at("chi2_exp_only"));
      row.set("floor", 1e3 * d(s, "sigma_th_GeV"));
      row.set("ci68_lo", 1e3 * c68.at(0)).set("ci68_hi", 1e3 * c68.at(1));
      row.set("ci95_lo", 1e3 * c95.at(0)).set("ci95_hi", 1e3 * c95.at(1));
      const auto z = scored(held_out_points(need_run(main, t), sys, "loo"));
      row.set("loo_rms_t", z.empty() ? kNaN : rms(t_values(z)));
      row.set("loo_rms_t_expected", expected_rms_t(z));
      const Value* f0 = find_run(floor0, t);
      const Value* s0 = f0 ? system_of(*f0, sys) : nullptr;
      if (s0 && s0->find("chi2")) {
        row.set("chi2_pdg_refit", s0->at("chi2"));
        const Value& a0 = analysis_of(*s0);
        const auto names = names_of(an);
        const auto v = list_of(an, "value"), e = list_of(an, "sigma");
        const auto v0 = list_of(a0, "value");
        std::string worst;
        double shift = kNaN;
        for (std::size_t i = 0; i < names.size(); ++i) {
          const int j = name_index(a0, names[i]);
          if (j < 0 || !(e[i] > 0)) continue;
          const double x = std::fabs(v0[j] - v[i]) / e[i];
          if (worst.empty() || x > shift) {
            worst = names[i];
            shift = x;
          }
        }
        row.set("shift_par", worst).set("shift_sigma", shift);
      }
      out.push_back(std::move(row));
    }
  }
  return out;
}

Rows calibration_rows(const Records& main, const Records& cv,
                      const Tags& tags) {
  Rows out;
  for (const std::string sys : kSystems)
    for (const std::string kind : {"loo", "lmo"}) {
      const Records& runs = kind == "loo" ? main : cv;
      std::vector<Point> points;
      std::vector<double> per_model;
      for (const auto& t : tags) {
        const Value* run = find_run(runs, t);
        if (!run) continue;
        const auto sc = scored(held_out_points(*run, sys, kind));
        points.insert(points.end(), sc.begin(), sc.end());
        per_model.push_back(rms(t_values(sc)));
      }
      if (points.empty()) continue;
      std::vector<double> in1, in2, e1, e2;
      for (const auto& q : points) {
        in1.push_back(std::fabs(q.t) < 1);
        in2.push_back(std::fabs(q.t) < 2);
        e1.push_back(student_coverage(1, q.nu_left));
        e2.push_back(student_coverage(2, q.nu_left));
      }
      Value row = Value::object();
      row.set("system", sys).set("kind", kind);
      row.set("n", static_cast<int>(points.size()));
      row.set("rms_t", rms(t_values(points)));
      row.set("rms_t_expected", expected_rms_t(points));
      row.set("in1", mean_of(in1)).set("in1_expected", mean_of(e1));
      row.set("in2", mean_of(in2)).set("in2_expected", mean_of(e2));
      row.set("median_rms_t_per_model", median(per_model));
      out.push_back(std::move(row));
    }
  return out;
}

Rows scaling_rows(const Records& main, const Tags& tags) {
  struct Data {
    std::vector<double> r, se;
    std::array<std::vector<double>, 3> u;
    int nu = 0;
  };
  Rows out;
  for (const auto& t : tags) {
    Value row = row_of(t);
    std::array<Data, 2> sys;
    for (int k = 0; k < 2; ++k) {
      const Value& s = need_system(need_run(main, t), kSystems[k]);
      for (const auto& x : s.at("states").items()) {
        if (!truthy(x, "in_fit")) continue;
        sys[k].r.push_back(d(x, "model_GeV") - d(x, "pdg_GeV"));
        sys[k].se.push_back(d(x, "sigma_exp_GeV"));
        sys[k].u[0].push_back(1.0);
        sys[k].u[1].push_back(d(x, "v2"));
        sys[k].u[2].push_back(d(x, "p4_term_GeV"));
      }
      sys[k].nu = s.at("nu").integer();
    }
    for (int law = 0; law < 3; ++law) {
      const auto chi2 = [&](int k, double kappa) {
        const Data& x = sys[k];
        double s = 0;
        for (std::size_t i = 0; i < x.r.size(); ++i) {
          const double e = kappa * x.u[law][i];
          s += x.r[i] * x.r[i] / (x.se[i] * x.se[i] + e * e);
        }
        return s;
      };
      const auto solve = [](const std::function<double(double)>& f) {
        return f(0.0) <= 0 ? 0.0 : decreasing_root(f);
      };
      const double nu_c = sys[0].nu, nu_b = sys[1].nu;
      const double kc = solve([&](double k) { return chi2(0, k) - nu_c; });
      const double kb = solve([&](double k) { return chi2(1, k) - nu_b; });
      const double kp = solve(
          [&](double k) { return chi2(0, k) + chi2(1, k) - nu_c - nu_b; });
      const double F = (chi2(0, kp) / nu_c) / (chi2(1, kp) / nu_b);
      const std::string name = kScalingLaws[law];
      row.set(name + "_kc", kc).set(name + "_kb", kb);
      row.set(name + "_ratio", kb > 0 ? kc / kb : kNaN);
      row.set(name + "_p", variance_ratio_test(F, nu_c, nu_b));
    }
    out.push_back(std::move(row));
  }
  return out;
}

Rows limits_rows(const Records& runs, const Tags& tags) {
  // D0 D0bar, B+ B-
  const std::map<std::string, double> threshold{{"ccbar", 3.7297},
                                                {"bbar", 10.5590}};
  Rows out;
  for (const auto& t : tags) {
    const Value* r = find_run(runs, t);
    if (!r) continue;
    for (const auto& s : r->at("systems").items()) {
      const std::string sys = s.str("system", "");
      if (!threshold.count(sys) || !s.find("sigma_th_GeV")) continue;
      std::map<std::string, Point> points;
      for (const auto& q : held_out_points(*r, sys, "loo")) points[q.label] = q;
      const double floor = d(s, "sigma_th_GeV");
      for (const auto& x : s.at("states").items()) {
        const double resid = 1e3 * (d(x, "model_GeV") - d(x, "pdg_GeV"));
        const double w = x.number("floor_w", 1.0);
        double oos = resid, err = 0;
        if (truthy(x, "in_fit")) {
          const auto it = points.find(x.str("label", ""));
          if (it == points.end() || !std::isfinite(it->second.miss)) continue;
          oos = 1e3 * it->second.miss;
          err = 1e3 * it->second.sd;
        } else {
          const auto sq = [&](const char* key) {
            const double v = d(x, key);
            return std::isnan(v) ? 0.0 : v * v;
          };
          err =
              1e3 * std::sqrt((floor * w) * (floor * w) + sq("sigma_par_GeV") +
                              sq("sigma_num_GeV") + sq("sigma_exp_GeV"));
        }
        Value row = row_of(t);
        row.set("system", sys).set("state", x.at("label"));
        row.set("in_fit", x.at("in_fit")).set("r_rms_fm", x.at("r_rms_fm"));
        row.set("v2", x.at("v2"));
        row.set("p4_term_MeV", 1e3 * d(x, "p4_term_GeV"));
        row.set("below_threshold_MeV",
                1e3 * (threshold.at(sys) - d(x, "pdg_GeV")));
        row.set("resid_MeV", resid)
            .set("resid_oos_MeV", oos)
            .set("err_MeV", err);
        row.set("floor_MeV", 1e3 * floor * w);
        out.push_back(std::move(row));
      }
    }
  }
  return out;
}

Rows binned_residuals(const Rows& rows, const std::string& key,
                      const std::vector<double>& edges) {
  Rows out;
  for (const std::string sys : kSystems)
    for (std::size_t e = 0; e + 1 < edges.size(); ++e) {
      const double lo = edges[e], hi = edges[e + 1];
      std::vector<const Value*> bin;
      for (const auto& r : rows) {
        const double v = cell_number(r, key);
        if (r.str("system", "") == sys && lo <= v && v < hi) bin.push_back(&r);
      }
      if (bin.empty()) continue;
      std::set<std::string> states, fitted;
      for (const Value* r : bin) {
        states.insert(r->str("state", ""));
        if (truthy(*r, "in_fit")) fitted.insert(r->str("state", ""));
      }
      Value row = Value::object();
      row.set("system", sys).set("bin", num("%g", lo) + "–" + num("%g", hi));
      row.set("states", static_cast<int>(states.size()));
      row.set("fitted", static_cast<int>(fitted.size()));
      // each model is one sample: its RMS, then the median over models
      const auto median_rms =
          [](const std::map<std::string, std::vector<double>>& m) {
            std::vector<double> x;
            for (const auto& [t, v] : m) x.push_back(rms(v));
            return x.empty() ? kNaN : median(x);
          };
      for (const bool below : {true, false}) {
        std::map<std::string, std::vector<double>> per;
        std::set<std::string> side;
        for (const Value* r : bin)
          if ((cell_number(*r, "below_threshold_MeV") > 0) == below) {
            per[r->str("tag", "")].push_back(cell_number(*r, "resid_oos_MeV"));
            side.insert(r->str("state", ""));
          }
        const std::string name = below ? "below" : "above";
        row.set("n_" + name, static_cast<int>(side.size()));
        row.set("rms_" + name + "_MeV", median_rms(per));
      }
      std::map<std::string, std::vector<double>> floors;
      for (const Value* r : bin)
        floors[r->str("tag", "")].push_back(cell_number(*r, "floor_MeV"));
      row.set("rms_floor_MeV", median_rms(floors));
      out.push_back(std::move(row));
    }
  return out;
}

Rows floor_study_rows(const Records& base, const Records& base_cv,
                      const Records& shapes_runs, const Tags& tags,
                      const std::vector<std::string>& shapes) {
  Rows out;
  for (const auto& t : tags) {
    const Value* b = find_run(base, t);
    if (!b) continue;
    const LogDensities ref = log_densities(b, find_run(base_cv, t));
    std::vector<std::tuple<std::string, const Value*, const Value*>> variants{
        {"uniform", b, find_run(base_cv, t)}};
    for (const auto& sh : shapes) {
      const Value* r = find_run(shapes_runs, t + "-" + sh);
      variants.emplace_back(sh, r, r);
    }
    for (const auto& [shape, run, cv] : variants) {
      if (!run) continue;
      const LogDensities ld = log_densities(run, cv);
      Value row = row_of(t);
      row.set("shape", shape);
      for (const std::string sys : kSystems)
        row.set(sys + "_floor_MeV",
                1e3 * d(need_system(*run, sys), "sigma_th_GeV"));
      for (const std::string kind : {"loo", "lmo"}) {
        double total = 0;
        for (const auto& [k, v] : ld)
          if (std::get<0>(k) == kind) total += v;
        const Paired p = paired_by_kind(ref, ld, kind);
        row.set("elpd_" + kind, total)
            .set("d_" + kind, p.delta)
            .set("se_" + kind, p.se);
      }
      std::vector<double> pulls;
      for (const std::string sys : kSystems)
        for (const auto& x : need_system(*run, sys).at("states").items())
          if (!truthy(x, "in_fit") && std::isfinite(d(x, "pull")))
            pulls.push_back(d(x, "pull"));
      row.set("above_pull_rms", rms(pulls));
      out.push_back(std::move(row));
    }
  }
  return out;
}

Rows floor_study_summary(const Rows& rows) {
  struct Total {
    int models = 0, loo_up = 0, loo_down = 0, lmo_up = 0, lmo_down = 0;
    double loo = 0, lmo = 0;
    std::vector<double> pulls;
  };
  std::vector<std::string> order;
  std::map<std::string, Total> by;
  for (const auto& r : rows) {
    const std::string shape = r.str("shape", "");
    if (!by.count(shape)) order.push_back(shape);
    Total& t = by[shape];
    ++t.models;
    t.loo += cell_number(r, "elpd_loo");
    t.lmo += cell_number(r, "elpd_lmo");
    const auto count = [&](const std::string& kind, int& up, int& down) {
      const double x = cell_number(r, "d_" + kind),
                   se = cell_number(r, "se_" + kind);
      if (std::isfinite(x) && std::isfinite(se)) {
        up += x > 2 * se;
        down += x < -2 * se;
      }
    };
    count("loo", t.loo_up, t.loo_down);
    count("lmo", t.lmo_up, t.lmo_down);
    t.pulls.push_back(cell_number(r, "above_pull_rms"));
  }
  Rows out;
  for (const auto& shape : order) {
    const Total& t = by[shape];
    Value r = Value::object();
    r.set("shape", shape).set("models", t.models);
    r.set("elpd_loo", t.loo).set("elpd_lmo", t.lmo);
    r.set("loo_up", t.loo_up).set("loo_down", t.loo_down);
    r.set("lmo_up", t.lmo_up).set("lmo_down", t.lmo_down);
    r.set("above_pull_rms_median", median(t.pulls));
    out.push_back(std::move(r));
  }
  return out;
}

Rows rel_rows(const Records& base, const Records& base_cv, const Records& rel) {
  Rows out;
  for (const auto& [key, rr] : rel) {
    if (!key.ends_with("-rel")) continue;
    const std::string t = key.substr(0, key.size() - 4);
    const Value* nr = find_run(base, t);
    if (!nr) continue;
    Value row = row_of(t);
    const LogDensities a = log_densities(nr, find_run(base_cv, t));
    const LogDensities b = log_densities(&rr, &rr);
    const std::pair<std::string, const Value*> kinds[] = {{"nr", nr},
                                                          {"rel", &rr}};
    for (const std::string sys : kSystems) {
      for (const auto& [kind, run] : kinds) {
        const Value& s = need_system(*run, sys);
        row.set(kind + "_" + sys + "_floor", 1e3 * d(s, "sigma_th_GeV"));
        row.set(kind + "_" + sys + "_pred", rms(residuals_mev(s, false)));
      }
      const Paired p = paired_by_state(a, b, sys);
      row.set("d_" + sys, p.delta).set("se_" + sys, p.se);
      const Value* nj = analysis_of(need_system(rr, sys)).find("nested");
      row.set("rel_" + sys + "_n",
              nj && !nj->is_null() ? nj->at("chosen") : Value(0));
    }
    for (const auto& [kind, run] : kinds)
      row.set(kind + "_bc", bc_offset(*run));
    out.push_back(std::move(row));
  }
  return out;
}

Rows truncation_rows(const Records& main, const Tags& tags) {
  Rows out;
  for (const auto& t : tags)
    for (const std::string sys : kSystems) {
      const Value* s = system_of(need_run(main, t), sys);
      if (!s) continue;
      const Value* tr = analysis_of(*s).find("truncation");
      if (!tr || tr->is_null()) continue;
      Value row = row_of(t);
      row.set("system", sys);
      row.set("sigma_a", 1e3 * d(*tr, "sigma_a_GeV"));
      row.set("floor", 1e3 * d(*s, "sigma_th_GeV"));
      row.set("ratio", d(*tr, "sigma_a_GeV") / d(*s, "sigma_th_GeV"));
      row.set("nu", tr->at("nu")).set("chi2_nu", d(*tr, "chi2") / d(*tr, "nu"));
      row.set("p", tr->at("p")).set("lam", tr->at("lambda"));
      row.set("lam_err", tr->at("lambda_err"));
      out.push_back(std::move(row));
    }
  return out;
}

Rows joint_rows(const Records& main, const Records& joint, const Tags& tags) {
  Rows out;
  for (const auto& t : tags) {
    const Value* j = find_run(joint, t);
    if (!j || !j->find("joint")) continue;
    const Value& jj = j->at("joint");
    std::string shared;
    for (const auto& x : jj.at("shared").items())
      shared += (shared.empty() ? "" : ",") + x.str();
    Value row = row_of(t);
    row.set("shared", shared).set("dchi2", jj.at("dchi2")).set("k", jj.at("k"));
    row.set("p", jj.at("p"));
    row.set("floor_c", 1e3 * d(jj, "sigma_th_ccbar_GeV"));
    row.set("floor_b", 1e3 * d(jj, "sigma_th_bbar_GeV"));
    const Value& r = need_run(main, t);
    for (const auto& [sys, key] :
         {std::pair<std::string, std::string>{"ccbar", "c"}, {"bbar", "b"}}) {
      const Value& s = need_system(r, sys);
      const Value& a = analysis_of(s);
      const int i = name_index(a, "b");
      if (i >= 0) {
        row.set("b_" + key, a.at("value").items()[i]);
        row.set("b_" + key + "_err", a.at("sigma").items()[i]);
      }
      row.set("floor_" + key + "_sep", 1e3 * d(s, "sigma_th_GeV"));
    }
    const int i = name_index(jj, "b");
    if (i >= 0)
      row.set("b_joint", jj.at("value").items()[i])
          .set("b_joint_err", jj.at("sigma").items()[i]);
    row.set("bc_sep", bc_offset(r)).set("bc_joint", bc_offset(*j));
    out.push_back(std::move(row));
  }
  return out;
}

Rows width_rows(const Records& main, const Tags& tags) {
  Rows out;
  for (const auto& t : tags)
    for (const std::string sys : kSystems) {
      const Value* widths = need_system(need_run(main, t), sys).find("widths");
      if (!widths) continue;
      for (const auto& w : widths->items()) {
        if (!truthy(w, "pdg_keV")) continue;
        Value row = row_of(t);
        row.set("system", sys).set("state", w.at("label"));
        row.set("process", w.at("process")).set("lo", w.at("lo_keV"));
        row.set("nlo", w.at("nlo_keV")).set("nlo_lo", w.at("nlo_band_lo_keV"));
        row.set("nlo_hi", w.at("nlo_band_hi_keV")).set("pdg", w.at("pdg_keV"));
        row.set("pdg_err", w.at("pdg_err_keV"));
        row.set("derived",
                w.find("pdg_derived") ? w.at("pdg_derived") : Value(0));
        row.set("nlo_err_par", copy_or_nan(w, "nlo_err_par_keV"));
        row.set("nlo_err_th", copy_or_nan(w, "nlo_err_th_keV"));
        row.set("pull", copy_or_nan(w, "pull"));
        row.set("lo_ratio", d(w, "lo_keV") / d(w, "pdg_keV"));
        row.set("nlo_ratio", d(w, "nlo_keV") / d(w, "pdg_keV"));
        out.push_back(std::move(row));
      }
    }
  return out;
}

Rows width_ratio_rows(const Records& main, const Tags& tags) {
  // normalisation and the QCD factor (nearly) cancel
  const std::array<std::array<const char*, 3>, 5> ratios{
      {{"psi(2S)", "J/psi(1S)", "e+ e-"},
       {"Upsilon(2S)", "Upsilon(1S)", "e+ e-"},
       {"Upsilon(3S)", "Upsilon(1S)", "e+ e-"},
       {"Upsilon(4S)", "Upsilon(1S)", "e+ e-"},
       {"chi_c2(1P)", "chi_c0(1P)", "gamma gamma"}}};
  Rows out;
  for (const auto& t : tags) {
    std::map<std::pair<std::string, std::string>, const Value*> ws;
    for (const std::string sys : kSystems)
      if (const Value* widths =
              need_system(need_run(main, t), sys).find("widths"))
        for (const auto& w : widths->items())
          ws[{w.str("label", ""), w.str("process", "")}] = &w;
    for (const auto& [numerator, denominator, process] : ratios) {
      const auto a = ws.find({numerator, process}),
                 b = ws.find({denominator, process});
      if (a == ws.end() || b == ws.end() || !truthy(*a->second, "pdg_keV") ||
          !truthy(*b->second, "pdg_keV"))
        continue;
      const Value &x = *a->second, &y = *b->second;
      const double pr = d(x, "pdg_keV") / d(y, "pdg_keV");
      Value row = row_of(t);
      row.set("ratio", std::string(numerator) + " / " + denominator);
      row.set("model_lo", d(x, "lo_keV") / d(y, "lo_keV"));
      row.set("model_nlo", d(x, "nlo_keV") / d(y, "nlo_keV"));
      row.set("pdg", pr);
      row.set("pdg_err",
              pr * std::hypot(d(x, "pdg_err_keV") / d(x, "pdg_keV"),
                              d(y, "pdg_err_keV") / d(y, "pdg_keV")));
      out.push_back(std::move(row));
    }
  }
  return out;
}

Rows common_floor_rows(const Records& floor2, const Tags& tags) {
  Rows out;
  for (const auto& t : tags) {
    const Value* r = find_run(floor2, t);
    if (!r) continue;
    Value row = row_of(t);
    double total = 0;
    int nu = 0, seen = 0;
    for (const std::string sys : kSystems) {
      const Value* s = system_of(*r, sys);
      if (!s || !s->find("chi2")) break;
      const double chi2 = d(*s, "chi2");
      const int n = s->at("nu").integer();
      row.set(sys + "_chi2nu", chi2 / n).set(sys + "_p", chi2_tail(chi2, n));
      total += chi2;
      nu += n;
      ++seen;
    }
    if (seen != 2) continue;
    row.set("chi2nu", total / nu).set("p", chi2_tail(total, nu));
    out.push_back(std::move(row));
  }
  std::stable_sort(out.begin(), out.end(), [](const Value& a, const Value& b) {
    return cell_number(a, "p") > cell_number(b, "p");
  });
  return out;
}

// two stored fits of the same model carry the same widths
bool widths_agree(const Value* a, const Value* b, double rtol) {
  if (!a || !b) return false;
  const auto of = [](const Value& s) {
    std::map<std::pair<std::string, std::string>, double> m;
    if (const Value* widths = s.find("widths"))
      for (const auto& w : widths->items())
        m[{w.str("label", ""), w.str("process", "")}] = d(w, "lo_keV");
    return m;
  };
  const auto x = of(*a), y = of(*b);
  int common = 0;
  for (const auto& [k, v] : x) {
    if (!y.count(k)) continue;
    ++common;
    if (!(std::fabs(v - y.at(k)) <= rtol * std::max(std::fabs(v), 1e-12)))
      return false;
  }
  return common > 0;
}

Rows decay_rows(const Records& main, const Records& stats, const Tags& tags,
                const Records& reference) {
  Rows out;
  for (const auto& t : tags) {
    if (!find_run(main, t)) continue;
    for (const std::string sys : kSystems) {
      const Value* s = system_of(need_run(main, t), sys);
      if (!s) continue;
      const Value* db = analysis_of(*s).find("decay_benchmark");
      if (!db || db->is_null()) continue;
      const auto pulls = numbers_of(db->at("pulls"));
      std::size_t i = 0;
      for (std::size_t k = 1; k < pulls.size(); ++k)
        if (std::fabs(pulls[k]) > std::fabs(pulls[i])) i = k;
      const Value* st = find_run(stats, t);
      const Value* rr = find_run(reference, t);
      const Value* ref = rr ? system_of(*rr, sys) : nullptr;
      const Value* sst = st ? system_of(*st, sys) : nullptr;
      double ppp = kNaN;
      if (widths_agree(ref, sst))
        if (const Value* sdb = analysis_of(*sst).find("decay_benchmark"))
          ppp = d(*sdb, "ppp");
      const auto lg = decay_log_chi2(*s);
      Value row = row_of(t);
      row.set("system", sys).set("n", db->at("n"));
      row.set("chi2n", d(*db, "chi2") / d(*db, "n")).set("p", db->at("p"));
      row.set("ppp", ppp).set("worst", db->at("labels").items().at(i));
      row.set("worst_pull", db->at("pulls").items().at(i));
      row.set("log_chi2n", lg ? lg->chi2 / lg->n : kNaN);
      row.set("log_p", lg ? chi2_sf(lg->chi2, lg->n) : kNaN);
      row.set("log_worst", lg ? lg->worst : std::string());
      row.set("log_worst_z", lg ? lg->worst_z : kNaN);
      out.push_back(std::move(row));
    }
  }
  return out;
}

Rows bayes_rows(const Records& stats, const Tags& tags) {
  Rows out;
  for (const auto& t : tags) {
    const Value* r = find_run(stats, t);
    if (!r) continue;
    for (const std::string sys : kSystems) {
      const Value* m = analysis_of(need_system(*r, sys)).find("mcmc");
      if (!m || m->is_null() || !m->find("sigma_th_median_GeV")) continue;
      const auto rhat = numbers_of(m->at("rhat")),
                 neff = numbers_of(m->at("n_eff"));
      Value row = row_of(t);
      row.set("system", sys);
      row.set("sth_med", 1e3 * d(*m, "sigma_th_median_GeV"));
      row.set("sth_lo", 1e3 * d(*m, "sigma_th_q16_GeV"));
      row.set("sth_hi", 1e3 * d(*m, "sigma_th_q84_GeV"));
      row.set("ppp_chi2", m->at("ppp_chi2")).set("ppp_max", m->at("ppp_max"));
      row.set("rhat_max", *std::max_element(rhat.begin(), rhat.end()));
      row.set("neff_min", *std::min_element(neff.begin(), neff.end()));
      out.push_back(std::move(row));
    }
  }
  return out;
}

Rows mass_width_rows(const Records& main, const Records& widths,
                     const Tags& tags) {
  Rows out;
  for (const auto& t : tags) {
    const Value* r = find_run(widths, t);
    if (!r) continue;
    for (const std::string sys : kSystems) {
      const Value* m = analysis_of(need_system(*r, sys)).find("mass_width_fit");
      if (!m || m->is_null()) continue;
      const auto shift = numbers_of(m->at("shift_sigma"));
      std::size_t i = 0;
      for (std::size_t k = 1; k < shift.size(); ++k)
        if (std::fabs(shift[k]) > std::fabs(shift[i])) i = k;
      Value row = row_of(t);
      row.set("system", sys);
      row.set("floor_mass_only",
              1e3 * d(need_system(need_run(main, t), sys), "sigma_th_GeV"));
      row.set("floor_combined", 1e3 * d(*m, "sigma_th_GeV"));
      row.set("chi2w_n", d(*m, "chi2_widths") / d(*m, "n_widths"));
      row.set("p_w", m->at("p_widths"));
      row.set("shift_par", m->at("names").items().at(i));
      row.set("shift", m->at("shift_sigma").items().at(i));
      out.push_back(std::move(row));
    }
  }
  return out;
}

}  // namespace qgem::analysis
