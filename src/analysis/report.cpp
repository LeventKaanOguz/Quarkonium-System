#include "analysis/report.hpp"

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <functional>
#include <limits>
#include <map>
#include <set>
#include <stdexcept>

#include "analysis/markdown.hpp"
#include "analysis/selection.hpp"
#include "analysis/states.hpp"
#include "analysis/statistics.hpp"
#include "data/pdg.hpp"
#include "stats/stats.hpp"

namespace qgem::analysis {

namespace fs = std::filesystem;
using api::Value;
using Strings = std::vector<std::string>;

namespace {
constexpr double kNaN = std::numeric_limits<double>::quiet_NaN();
constexpr double kInf = std::numeric_limits<double>::infinity();
const std::vector<std::string> kShapes{"v2", "p4", "r"};

Strings repeat(const std::string& x, std::size_t n) { return Strings(n, x); }
Strings operator+(Strings a, const Strings& b) {
  a.insert(a.end(), b.begin(), b.end());
  return a;
}

std::string table(const Rows& rows, const Strings& keys, const Strings& heads,
                  const Strings& formats) {
  return md_table(rows, columns(keys, heads, formats));
}

std::vector<double> column(const Rows& rows, const std::string& key) {
  std::vector<double> out;
  for (const auto& r : rows) out.push_back(cell_number(r, key));
  return out;
}

int count_below(const Rows& rows, const std::string& key, double limit) {
  int n = 0;
  for (const auto& r : rows) n += cell_number(r, key) < limit;
  return n;
}

Rows of_system(const Rows& rows, const std::string& system) {
  Rows out;
  for (const auto& r : rows)
    if (r.str("system", "") == system) out.push_back(r);
  return out;
}

bool contains(const Tags& v, const std::string& x) {
  return std::find(v.begin(), v.end(), x) != v.end();
}

Rows with_tags(const Rows& rows, const Tags& tags) {
  Rows out;
  for (const auto& r : rows)
    if (contains(tags, r.str("tag", ""))) out.push_back(r);
  return out;
}

const Value* row_with_tag(const Rows& rows, const std::string& tag) {
  for (const auto& r : rows)
    if (r.str("tag", "") == tag) return &r;
  return nullptr;
}

std::string joined(const Strings& v, const std::string& sep) {
  std::string s;
  for (const auto& x : v) s += (s.empty() ? "" : sep) + x;
  return s;
}

Strings failures(const Value& row) {
  Strings out;
  for (const auto& f : row.at("fails").items()) out.push_back(f.str());
  return out;
}

std::string selection_text(const Selection& s, const Rows& rows) {
  int n_lin = 0, n_log = 0;
  const Value *winner = nullptr, *best = nullptr, *by_count = nullptr;
  for (const auto& r : rows) {
    n_lin += r.str("verdict_linear", "") == "pass";
    n_log += r.str("verdict_log", "") == "pass";
    // the v1.0.0 count rule: fewest failed checks, then the AIC
    if (!by_count ||
        std::pair(cell_number(r, "n_fail"), cell_number(r, "aic")) <
            std::pair(cell_number(*by_count, "n_fail"),
                      cell_number(*by_count, "aic")))
      by_count = &r;
  }
  if (s.winner) winner = row_with_tag(rows, *s.winner);
  if (s.best_compromise) best = row_with_tag(rows, *s.best_compromise);
  std::string out =
      "## Model selection (pre-registered rule; decay test amended)\n\n"
      "A model wins only if it (1) reproduces the observables, masses and "
      "decays: no rejection at α = 0.05 after Holm's correction over its four "
      "Pearson χ² tests, and (2) is physically sound: non-degenerate, basis "
      "converged, radial nodes = radial quantum number, m_b − m_c in the "
      "heavy-quark window, √b in 0.44 ± 0.04 GeV (lattice), 1P centre of "
      "gravity − h at the PDG value, ⟨v²⟩ < 0.5; each within 2σ. Among those, "
      "the lowest AIC = χ²_masses + χ²_decays + 2p. The rule and its "
      "thresholds were fixed before the final sweeps (docs/EXPLANATION.md of "
      "v1.4.0). Amendment, made after the results were seen: the registered "
      "decay test is linear in Γ with a theory error ∝ Γ_NLO, so its pull is "
      "bounded below by −1/f and it cannot reject an overprediction. Gate 1 "
      "now "
      "requires both the registered linear test and the same test on "
      "ln(Γ_PDG/Γ_NLO) (log; symmetric, milder on underpredictions), each with "
      "Holm over its four tests: the amendment only adds rejections. Ranking "
      "and tiebreak: the registered AIC (linear decays). The best compromise "
      "is "
      "the model whose worst failed check is the mildest (standard deviations "
      "of exceedance, `src/analysis/selection.cpp`). Verdicts: linear = the "
      "rule as "
      "registered (" +
      std::to_string(n_lin) + " pass), log = log form alone (" +
      std::to_string(n_log) + " pass), both = the amended rule.\n\n" +
      table(
          rows,
          {"label", "p_mass_ccbar", "p_mass_bbar", "p_lin_decay_ccbar",
           "p_lin_decay_bbar", "p_decay_ccbar", "p_decay_bbar", "aic", "n_fail",
           "severity", "verdict_linear", "verdict_log", "verdict"},
          {"configuration", "p masses cc̄", "p masses bb̄", "p decays cc̄ linear",
           "p decays bb̄ linear", "p decays cc̄ log", "p decays bb̄ log", "AIC",
           "failed checks", "worst failure (σ)", "linear", "log", "both"},
          {"", ".3g", ".3g", ".3g", ".3g", ".3g", ".3g", ".1f", "d", ".1f", "",
           "", ""}) +
      "\n";
  out += "**Winner: ";
  if (winner) {
    out += winner->str("label", "") + "** (AIC " +
           num("%.1f", cell_number(*winner, "aic")) + ").";
  } else {
    if (!best || !by_count)
      throw std::runtime_error("selection: no model to report");
    const int n = static_cast<int>(cell_number(*best, "n_fail"));
    out +=
        "none.** No model passes both gates. Best compromise (mildest worst "
        "failure; ties: fewer failed checks, then registered AIC): " +
        best->str("label", "") + " (worst failure " +
        num("%.1f", cell_number(*best, "severity")) + " σ; " +
        std::to_string(n) + " failed check" + (n != 1 ? "s" : "") + ": " +
        joined(failures(*best), "; ") +
        "). The v1.0.0 count rule (fewest failed checks) would name " +
        by_count->str("label", "") + " (worst failure " +
        num("%.1f", cell_number(*by_count, "severity")) + " σ).";
  }
  Rows ranked = rows;
  std::stable_sort(
      ranked.begin(), ranked.end(), [](const Value& a, const Value& b) {
        const auto key = [](const Value& r) {
          return std::tuple(cell_number(r, "severity"),
                            cell_number(r, "n_fail"), cell_number(r, "aic"));
        };
        return key(a) < key(b);
      });
  out +=
      "\n\nRanking by the worst failed check (σ = standard deviations of "
      "exceedance; goodness-of-fit tests from their Holm-adjusted p, windows "
      "in parametric σ beyond the edge, cog − h in half its tolerance, ⟨v²⟩ "
      "with its threshold as 2σ):\n\n" +
      table(ranked, {"label", "severity", "n_fail", "aic"},
            {"configuration", "worst failure (σ)", "failed checks", "AIC"},
            {"", ".1f", "d", ".1f"}) +
      "\nFailed checks per model (σ of each):\n\n";
  for (const auto& r : rows) {
    Strings parts;
    for (const auto& f : failures(r)) {
      const Value* z = r.at("sev").find(f);
      const double v =
          z && z->type() == Value::Type::Number ? z->number() : kInf;
      parts.push_back(f + " [" + (std::isfinite(v) ? num("%.1f", v) : "inf") +
                      " σ]");
    }
    out += "- " + r.str("label", "") + ": " +
           (parts.empty() ? "none" : joined(parts, "; ")) + "\n";
  }
  return out + "\n";
}

// model selection and the goodness of fit, then the diagnostics
std::string goodness_section(const Sweeps& sw, const PdgDatabase& pdg,
                             Report& rep) {
  const Tags& phys = rep.physical;
  const Records floor2 = merge_systems(sw.floor2);
  const auto pf = pooled_floors(sw.main, physical_set(sw.main));
  const auto window = quark_mass_window(pdg);
  const Selection sel = select_both(
      SelectionInput{sw.main, floor2, sw.nested, phys, {pf[0], pf[1]}, window});
  const Rows& rows = sel.rows;
  const auto& chosen = sel.winner ? sel.winner : sel.best_compromise;
  if (!chosen) throw std::runtime_error("selection: the physical set is empty");
  rep.selected = *chosen;
  rep.has_winner = sel.winner.has_value();
  rep.add("selection", rows);
  std::string out = selection_text(sel, rows);

  // gate 2 at the central values alone: how much the parametric errors carry
  Strings central;
  for (const auto& r : rows) {
    bool ok = true;
    for (const std::string s : kSystems) {
      const double sb =
          r.find("sqrtb_" + s) ? cell_number(r, "sqrtb_" + s) : 0.44;
      ok = ok && kSqrtSigma[0] <= sb && sb <= kSqrtSigma[1] &&
           cell_number(r, "v2max_" + s) < kV2Max &&
           std::fabs(cell_number(r, "cogh_" + s)) <=
               cell_number(r, "cogh_" + s + "_tol");
    }
    const double dm = cell_number(r, "dm");
    if (ok && window.first <= dm && dm <= window.second)
      central.push_back(r.str("label", ""));
  }
  out +=
      "Sensitivity: with gate 2 at the central values (√b, m_b − m_c and "
      "⟨v²⟩ without the 2σ allowance), " +
      std::to_string(central.size()) + " of " + std::to_string(rows.size()) +
      " models pass it: " + (central.empty() ? "none" : joined(central, ", ")) +
      ".\n\n";

  const Rows common = common_floor_rows(floor2, phys);
  if (!common.empty()) {
    rep.add("chi2_common_floor", common);
    int pass = 0;
    for (const auto& r : common) pass += cell_number(r, "p") >= 0.05;
    out +=
        "## Goodness of fit: masses (Pearson χ² at the declared error)\n\n"
        "Every model refitted with the declared theory error of the masses, "
        "c c̄ " +
        num("%.2f", pf[0]) + " MeV and b b̄ " + num("%.2f", pf[1]) +
        " MeV: the Paule–Mandel random-effects estimator (Paule and Mandel "
        "1982) pooled over the physical set, so one error budget for all "
        "models, favouring none. χ²/ν and its p-value P(χ²_ν ≥ χ²) are the "
        "conventional test. Sorted by the combined p-value.\n\n" +
        table(
            common,
            {"label", "ccbar_chi2nu", "ccbar_p", "bbar_chi2nu", "bbar_p",
             "chi2nu", "p"},
            {"configuration", "χ²/ν cc̄", "p", "χ²/ν bb̄", "p", "χ²/ν both", "p"},
            {"", ".2f", ".3g", ".2f", ".3g", ".2f", ".3g"}) +
        "\n" + std::to_string(pass) + " of " + std::to_string(common.size()) +
        " models pass at 5 % (combined).\n\n";
  }
  const Rows decays = decay_rows(floor2, sw.stats, phys, sw.main);
  if (!decays.empty()) {
    rep.add("decay_benchmark", decays);
    out +=
        "## Goodness of fit: decays (held-out benchmark)\n\n"
        "The measured annihilation widths of the fitted states, predicted by "
        "the mass-only fit at the declared error (the fit graded above), "
        "which never saw them: Pearson χ² with V = V_exp + V_theory + V_par. "
        "Theory error: the truncation of the α_s series by scale variation "
        "(μ = M/4 … M, half the band, correlated within a process) in "
        "quadrature with the O(v²) relativistic correction of NRQCD power "
        "counting, ⟨v²⟩Γ. ppp: the Bayesian posterior predictive p-value of "
        "the same widths (stats sweep), linear form; – where the stats run "
        "predates the v1.1.0 S–D sign fix of the widths (its widths differ "
        "from the main run), since the stats sweep was not rerun. log: the "
        "amended form (the selection requires both), on ln(Γ_PDG/Γ_NLO) with "
        "the same errors taken relative (scale band correlated within a "
        "one-loop-factor class; parametric error diagonal), symmetric in "
        "over- and underprediction; z: the standardised log ratio of the "
        "worst width (z > 0: the model is too small).\n\n" +
        table(decays,
              {"label", "system", "n", "chi2n", "p", "ppp", "worst",
               "worst_pull", "log_chi2n", "log_p", "log_worst", "log_worst_z"},
              {"configuration", "system", "widths", "χ²/N linear", "p", "ppp",
               "largest pull", "pull", "χ²/N log", "p", "worst", "z"},
              {"", "", "d", ".2f", ".3g", ".3g", "", ".2f", ".2f", ".3g", "",
               "+.2f"}) +
        "\n";
  }
  const Rows bayes = bayes_rows(sw.stats, phys);
  if (!bayes.empty()) {
    rep.add("bayes", bayes);
    out +=
        "## Bayesian inference: the theory floor marginalised\n\n"
        "Posterior of the parameters and of σ_th (flat priors in u, i.e. in "
        "ln θ for positive parameters; flat in ln σ_th, scale invariant), "
        "Gaussian likelihood with its normalisation; 4 Metropolis chains. "
        "Posterior predictive p-values (Gelman, Meng and Stern 1996) for T = "
        "χ² and T = max|z|: small means the data are more discrepant than "
        "the model's own replicas. With σ_th marginalised the χ² check is "
        "not sensitive to the overall scale; max|z| flags single states.\n\n" +
        table(bayes,
              {"label", "system", "sth_med", "sth_lo", "sth_hi", "ppp_chi2",
               "ppp_max", "rhat_max", "neff_min"},
              {"configuration", "system", "σ_th median (MeV)", "16 %", "84 %",
               "ppp χ²", "ppp max|z|", "max R̂", "min n_eff"},
              {"", "", ".2f", ".2f", ".2f", ".3f", ".3f", ".3f", ".0f"}) +
        "\n";
  }
  const Rows trunc = truncation_rows(sw.main, phys);
  if (!trunc.empty()) {
    rep.add("truncation", trunc);
    out +=
        "## Diagnostic: the truncation estimate (A/B, non-relativistic "
        "kinetic energy)\n\n"
        "Not a grade (the grades above use standard methods); a physics "
        "diagnostic. σ_a is the part of the first omitted term, "
        "−⟨p⁴⟩(1/8m₁³ + 1/8m₂³), that the model's parameters cannot absorb "
        "(the model's own values shifted by the term and refitted; σ_a "
        "solves the floor equation for the unabsorbed residuals R). At σ_a, "
        "χ²/ν is the conventional test. λ: (PDG − model) = λR, 1 if the "
        "omitted term is the misfit, 0 if unrelated. Darwin, orbit-orbit and "
        "1/m potential terms are of the same order and also omitted, so σ_a "
        "estimates one term of the truncation, not all of it. Per model, σ_a "
        "is a self-consistency check, not a ranking: a less flexible model "
        "absorbs less of the term and passes more easily.\n\n" +
        table(trunc,
              {"label", "system", "sigma_a", "floor", "ratio", "nu", "chi2_nu",
               "p", "lam", "lam_err"},
              {"configuration", "system", "σ_a (MeV)", "fitted σ_th (MeV)",
               "σ_a/σ_th", "ν", "χ²/ν at σ_a", "p", "λ", "±"},
              {"", "", ".2f", ".2f", ".2f", "d", ".2f", ".3f", ".2f", ".2f"}) +
        "\n";
    for (const std::string s : kSystems) {
      const Rows rs = of_system(trunc, s);
      if (rs.empty()) continue;
      out += s +
             ": median σ_a/σ_th = " + num("%.2f", median(column(rs, "ratio"))) +
             ", median χ²/ν = " + num("%.2f", median(column(rs, "chi2_nu"))) +
             ", p < 0.05 in " + std::to_string(count_below(rs, "p", 0.05)) +
             " of " + std::to_string(rs.size()) +
             "; median λ = " + num("%.2f", median(column(rs, "lam"))) + ".\n\n";
    }
  }
  const Rows gof = gof_rows(sw.main, sw.floor0, phys);
  rep.add("goodness_of_fit", gof);
  double worst = -kInf;
  for (const auto& r : gof)
    worst = std::max(
        worst,
        chi2_log_sf(cell_number(r, r.find("chi2_pdg_refit") ? "chi2_pdg_refit"
                                                            : "chi2_pdg"),
                    static_cast<int>(cell_number(r, "nu"))));
  worst /= std::log(10.0);
  out +=
      "## Diagnostic: each model's own floor (physical set)\n\n"
      "σ_th: the Paule–Mandel estimator per model (χ² = N − p); its interval "
      "is the Q-profile interval (Viechtbauer 2007), the χ² test inverted. "
      "χ²_PDG: Cochran's Q, PDG errors only, at the floor fit and refitted "
      "(σ_th = 0). The largest p-value over the set is 10^" +
      num("%.0f", worst) +
      ": no model reaches the precision of the data. σ_th: the χ² test of "
      "'the model is accurate to σ_th' inverted (every σ_th it accepts at 68 "
      "% / 95 % CL). Shift: largest parameter change of the PDG-only refit, "
      "in units of the floor fit's error. t: standardised LOO miss, every "
      "term of its error from the refit without the state.\n\n" +
      table(gof,
            {"label", "system", "nu", "chi2_pdg", "chi2_pdg_refit", "floor",
             "ci68_lo", "ci68_hi", "ci95_lo", "ci95_hi", "shift_sigma",
             "shift_par", "loo_rms_t", "loo_rms_t_expected"},
            {"configuration", "system", "ν", "χ²_PDG", "χ²_PDG refit", "σ_th",
             "68 % lo", "68 % hi", "95 % lo", "95 % hi", "shift (σ)", "of",
             "RMS t (LOO)", "expected"},
            {"", "", "d", ".3g", ".3g", ".2f", ".2f", ".2f", ".2f", ".2f",
             ".1f", "", ".2f", ".2f"}) +
      "\n(σ_th and its intervals in MeV. The interval is the variance "
      "interval ν s²/σ² ~ χ²_ν: it assumes model errors independent across "
      "states, which the runs test below checks. The LOO RMS t mainly flags "
      "outliers: the floor was fitted to the same states.)\n\n";
  const Rows calibration = calibration_rows(sw.main, sw.cv, phys);
  rep.add("calibration", calibration);
  out +=
      "### Out-of-sample calibration (pooled over the physical set)\n\n" +
      table(calibration,
            {"system", "kind", "n", "rms_t", "rms_t_expected",
             "median_rms_t_per_model", "in1", "in1_expected", "in2",
             "in2_expected"},
            {"system", "held out", "points", "RMS t", "expected",
             "median RMS t per model", "|t| < 1", "expected", "|t| < 2",
             "expected"},
            {"", "", "d", ".2f", ".2f", ".2f", ".2f", ".2f", ".2f", ".2f"}) +
      "\n(expected: a t distribution with the refit's degrees of freedom; – "
      ": no finite RMS for ν ≤ 2. Points of different models share states, "
      "so the counts are descriptive. LMO is the external test of the scale: "
      "whole multiplets are predicted by a floor fitted without them.)\n\n";
  const Rows scaling = scaling_rows(sw.main, phys);
  rep.add("floor_scaling", scaling);
  Rows summary;
  for (const std::string law : kScalingLaws) {
    const auto p = column(scaling, law + "_p");
    Value r = Value::object();
    r.set("law", law).set("models", static_cast<int>(p.size()));
    r.set("ratio", median(column(scaling, law + "_ratio")));
    r.set("median_p", median(p));
    r.set("rejected", count_below(scaling, law + "_p", 0.05));
    summary.push_back(std::move(r));
  }
  out +=
      "### Does one accuracy scale describe both flavours?\n\n"
      "Floor of state i = κ·u_i with u = 1 (uniform), ⟨v²⟩_i, or "
      "⟨p⁴⟩_i/8m³ (the first kinetic term the non-relativistic Hamiltonian "
      "omits), from each model's own fit. κ solved per system; under one κ "
      "for both, F = (χ²_c/ν_c)/(χ²_b/ν_b) ~ F(ν_c, ν_b). With ν_c = 4 the "
      "test is weak: at 95 % it accepts κ_c/κ_b within about 0.33–2.2, so it "
      "rejects a wrong flavour scaling by a factor ≳ 3 but cannot tell ⟨v²⟩ "
      "from ⟨p⁴⟩/8m³.\n\n" +
      table(summary, {"law", "models", "ratio", "median_p", "rejected"},
            {"floor ∝", "models", "median κ_c/κ_b", "median p",
             "rejected at 5 %"},
            {"", "d", ".2f", ".2f", "d"}) +
      "\n";
  return out;
}

}  // namespace

Sweeps load_sweeps(const std::string& results) {
  if (!fs::is_directory(results))
    throw std::invalid_argument("no directory " + results);
  const auto load = [&](const char* name) {
    const std::string dir = results + "/" + name;
    return fs::is_directory(dir) ? load_records(dir) : Records{};
  };
  Sweeps s;
  s.main = load("main");
  s.lm = load("lm");
  s.minuit = load("minuit");
  s.floor = load("floor");
  s.floor0 = load("floor0");
  s.floor2 = load("floor2");
  s.cv = load("cv");
  s.stats = load("stats");
  s.nested = load("nested");
  s.bopt = load("bopt");
  s.bgrid = load("bgrid");
  s.joint = load("joint");
  s.joint2 = load("joint2");
  s.widths = load("widths");
  s.shape = load("shape");
  s.rel = load("rel");
  s.apriori = load("apriori");
  s.apriori_half = load("apriori_half");
  s.apriori_double = load("apriori_double");
  if (s.main.empty())
    throw std::invalid_argument(results + "/main: no runs (qs sweep main)");
  return s;
}

const Rows& Report::table(const std::string& name) const {
  static const Rows none;
  for (const auto& [n, rows] : tables)
    if (n == name) return rows;
  return none;
}
void Report::add(const std::string& name, Rows rows) {
  tables.emplace_back(name, std::move(rows));
}

double chi2_log_sf(double x, int nu) {
  if (nu <= 0) return kNaN;
  const double a = 0.5 * nu, z = 0.5 * std::max(x, 0.0);
  if (z <= a + 1) return std::log(chi2_sf(std::max(x, 0.0), nu));
  // Q(a, z) = exp(-z + a ln z - ln Gamma(a)) * continued fraction (Lentz)
  const double tiny = 1e-300;
  double b = z + 1 - a, c = 1 / tiny, d = 1 / b, h = d;
  for (int i = 1; i < 10000; ++i) {
    const double an = -i * (i - a);
    b += 2;
    d = an * d + b;
    if (std::fabs(d) < tiny) d = tiny;
    c = b + an / c;
    if (std::fabs(c) < tiny) c = tiny;
    d = 1 / d;
    const double step = d * c;
    h *= step;
    if (std::fabs(step - 1) < 1e-15) break;
  }
  return -z + a * std::log(z) - std::lgamma(a) + std::log(h);
}

Report build_report(const Sweeps& sw, const std::string& pdg_path) {
  const PdgDatabase pdg(pdg_path);
  Report rep;
  std::string text = "# Tables of the report (qs report)\n\n";
  check_basis({{"main", &sw.main},
               {"floor", &sw.floor},
               {"cv", &sw.cv},
               {"stats", &sw.stats},
               {"nested", &sw.nested},
               {"bopt", &sw.bopt},
               {"floor2", &sw.floor2}});
  const Rows ranking = summarize(sw.main);
  rep.add("ranking", ranking);
  rep.physical = physical_tags(ranking, sw.main);
  const Tags& phys = rep.physical;
  if (phys.empty())
    throw std::runtime_error("report: the physical set is empty");

  text +=
      "## Ranking by theory floor (main sweep)\n\n" +
      md_table(ranking,
               [] {
                 auto c = columns(
                     {"label", "ccbar_floor", "bbar_floor", "ccbar_loo_rms",
                      "bbar_loo_rms", "ccbar_pred_rms", "bbar_pred_rms",
                      "bc_diff", "degenerate"},
                     {"configuration", "σ_th cc̄", "σ_th bb̄", "LOO cc̄", "LOO bb̄",
                      "pred RMS cc̄", "pred RMS bb̄", "B_c − PDG", "degenerate"},
                     {"", ".1f", ".1f", ".1f", ".1f", ".1f", ".1f", ".0f", ""});
                 c.back().custom = [](const Value* v) {
                   return std::string(v && v->number() != 0 ? "yes" : "");
                 };
                 return c;
               }()) +
      "\n(all in MeV)\n\n";

  text += goodness_section(sw, pdg, rep);
  const std::string selected = rep.selected;
  const std::string kind =
      rep.has_winner ? "selected model" : "best compromise";

  Rows frows, f2rows;
  if (!sw.floor.empty()) {
    frows = floor_analysis(sw.floor);
    rep.add("information_criteria", frows);
    const Rows first(frows.begin(),
                     frows.begin() + std::min<std::size_t>(25, frows.size()));
    text +=
        "## Common 10 MeV floor: information criteria (both systems "
        "summed)\n\n" +
        ic_markdown(first);
    const Rows tests = nested_tests(frows);
    rep.add("nested_tests", tests);
    text += "## Nested-model tests (Wilks; Chernoff ½ on a boundary)\n\n" +
            table(tests,
                  {"null", "alt", "system", "dchi2", "dp", "p_value", "p_holm",
                   "p_bh", "verdict"},
                  {"null", "alternative", "system", "Δχ²", "Δp", "p-value",
                   "Holm", "BH", "verdict"},
                  {"", "", "", ".2f", "d", ".3g", ".3g", ".3g", ""}) +
            "\n" + wilks_summary(tests, "10 MeV");
  }

  const auto fl = pooled_floors(sw.main, physical_set(sw.main));
  const std::string FL = num("%.1f", fl[0]) + "/" + num("%.1f", fl[1]);
  const Records floor2 = merge_systems(sw.floor2);
  if (!floor2.empty()) {
    f2rows = floor_analysis(floor2);
    rep.add("information_criteria_floor2", f2rows);
    const Rows first(f2rows.begin(),
                     f2rows.begin() + std::min<std::size_t>(25, f2rows.size()));
    text += "## At the declared mass error (c c̄ " + num("%.2f", fl[0]) +
            " MeV, b b̄ " + num("%.2f", fl[1]) +
            " MeV, Paule–Mandel pooled over the physical set): information "
            "criteria\n\n" +
            ic_markdown(first);
    const Rows tests = nested_tests(f2rows);
    rep.add("nested_tests_floor2", tests);
    text += wilks_summary(tests, FL + " MeV");
  }

  if (!sw.minuit.empty() && !sw.lm.empty()) {
    const Rows m = minuit_analysis(sw.main, sw.lm, sw.minuit);
    rep.add("minimizers", m);
    text += "## Minimisers: σ_th (MeV) reached by each method\n\n";
    auto c = columns(
        {"label", "system", "lm_single_floor", "lm_multistart_floor",
         "minuit_floor", "final_floor", "minuit_valid", "max_minos_asym"},
        {"configuration", "system", "LM, 1 start", "LM, 9 starts",
         "Minuit2, 1 start", "final (seeded)", "Migrad valid",
         "max Minos asymmetry"},
        {"", "", ".1f", ".1f", ".1f", ".1f", "d", ".2f"});
    int stuck_lm = 0, stuck_mn = 0;
    for (const auto& r : m) {
      stuck_lm += cell_number(r, "lm_ms_excess") > 0.05;
      stuck_mn += cell_number(r, "minuit_excess") > 0.05;
    }
    text += md_table(m, c) + "\n";
    text +=
        "Of " + std::to_string(m.size()) +
        " system fits, LM with 9 starts ends > 5 % above the final floor in " +
        std::to_string(stuck_lm) + "; Minuit2 from one start in " +
        std::to_string(stuck_mn) + ".\n\n";
  }

  if (!sw.stats.empty()) {
    const Rows e = error_methods(sw.stats, sw.minuit);
    rep.add("error_methods", e);
    text +=
        "## Four error estimates\n\n"
        "Minos errors are blank where the one-start Minuit2 run is not "
        "valid or ends in another minimum than the fit (floors differing "
        "by more than 5 %).\n\n" +
        table(e,
              {"label", "system", "param", "value", "linear", "minos_lo",
               "minos_hi", "bootstrap", "mcmc", "jackknife", "mcmc_rhat"},
              {"configuration", "system", "param", "value", "linear", "Minos −",
               "Minos +", "bootstrap", "MCMC", "jackknife", "R̂"},
              {"", "", "", ".4f", ".4f", ".4f", ".4f", ".4f", ".4f", ".4f",
               ".3f"}) +
        "\n" + error_summary(e);
  }

  Tags with_spin;
  for (const auto& r : ranking)
    if (r.str("spin", "") != "none") with_spin.push_back(r.str("tag", ""));
  const Rows structure = residual_structure_rows(sw.main, with_spin);
  rep.add("residual_structure", structure);
  text += "## Residual structure (underfitting checks)\n\n" +
          table(with_tags(structure, phys),
                {"label", "ccbar_runs", "ccbar_runs_p", "bbar_runs",
                 "bbar_runs_p", "ccbar_runs_all_p", "bbar_runs_all_p",
                 "pull_rms", "pull_normal_p"},
                {"configuration", "runs cc̄", "p cc̄", "runs bb̄", "p bb̄",
                 "p cc̄ (all states)", "p bb̄ (all states)", "RMS LOO pull",
                 "Shapiro–Wilk p"},
                {"", "d", ".2f", "d", ".2f", ".2f", ".2f", ".2f", ".2f"}) +
          "\n(runs: Wald–Wolfowitz test on the signs of model − PDG ordered by "
          "mass, exact; few runs = residuals drifting together, the signature "
          "of a missing term)\n\n";
  const Rows folds = cv_rows(sw.cv, phys);
  if (!folds.empty()) {
    rep.add("kfold", folds);
    text +=
        "## Repeated 4-fold cross-validation (physical set; MeV)\n\n" +
        table(folds,
              {"label", "ccbar_kf_train", "ccbar_kf_test", "ccbar_kf_median",
               "bbar_kf_train", "bbar_kf_test", "bbar_kf_median"},
              {"configuration", "train cc̄", "test cc̄", "test median cc̄",
               "train bb̄", "test bb̄", "test median bb̄"},
              Strings{""} + repeat(".1f", 6)) +
        "\n";
  }
  const Rows grid = bgrid_rows(sw.bgrid);
  if (!grid.empty()) {
    rep.add("basis_grid", grid);
    Rows sorted = grid;
    std::stable_sort(
        sorted.begin(), sorted.end(), [](const Value& a, const Value& b) {
          const auto key = [](const Value& r) {
            return std::tuple(r.str("label", ""), r.str("system", ""),
                              cell_number(r, "r1"), cell_number(r, "rmax"));
          };
          return key(a) < key(b);
        });
    text +=
        "## Basis plane (n = 37): level sum above its minimum and the fit\n\n" +
        table(sorted,
              {"label", "system", "r1", "rmax", "trace_excess_MeV", "floor",
               "num_all"},
              {"configuration", "system", "r₁", "r_max",
               "level sum − min (MeV)", "σ_th (MeV)", "max σ_num (MeV)"},
              {"", "", "g", "g", ".3g", ".3f", ".3g"}) +
        "\n";
  }
  if (!sw.bopt.empty()) {
    Rows optimum;
    for (const auto& [t, r] : in_file_order(sw.bopt))
      for (const std::string s : kSystems) {
        const Value& system = need_system(*r, s);
        const Value& an = system.at("analysis");
        Value row = Value::object();
        row.set("label", label_of(t)).set("system", s);
        row.set("r1", an.at("basis_r1")).set("rmax", an.at("basis_rmax"));
        row.set("floor", 1e3 * number_or_nan(system, "sigma_th_GeV"));
        optimum.push_back(std::move(row));
      }
    rep.add("basis_optimum", optimum);
    text += "## Variational basis optimum per model and system (n = 37)\n\n" +
            table(optimum, {"label", "system", "r1", "rmax", "floor"},
                  {"configuration", "system", "r₁ (GeV⁻¹)", "r_max (GeV⁻¹)",
                   "σ_th (MeV)"},
                  {"", "", ".3f", ".1f", ".3f"}) +
            "\n";
  }

  const Rows identifiability = identifiability_rows(sw.main, ranking);
  rep.add("identifiability", identifiability);
  Rows shown;
  std::set<std::string> finite_labels, other_labels;
  for (const auto& r : identifiability)
    if (r.str("combination", "") != "covariance not finite") {
      shown.push_back(r);
      finite_labels.insert(r.str("label", ""));
    }
  for (const auto& r : identifiability)
    if (!finite_labels.count(r.str("label", "")))
      other_labels.insert(r.str("label", ""));
  text += "## Identifiability: what a degenerate fit cannot fix\n\n" +
          table(shown, {"label", "system", "combination", "rel_sigma"},
                {"configuration", "system",
                 "unconstrained direction (relative units)", "its relative σ"},
                {"", "", "", ".2g"});
  if (!other_labels.empty())
    text +=
        "\nNo finite covariance at all (a parameter with no effect, e.g. σ "
        "without spin terms): " +
        joined({other_labels.begin(), other_labels.end()}, ", ") + ".\n";
  text += "\n";
  const Rows universality = universality_rows(sw.main, phys);
  rep.add("universality", universality);
  {
    Strings keys, heads;
    for (const std::string k :
         {"alpha_s_z", "b_z", "sigma_z", "s_z", "sigma0_z", "alpha1_z"})
      if (std::any_of(universality.begin(), universality.end(),
                      [&](const Value& r) { return r.find(k) != nullptr; })) {
        keys.push_back(k);
        heads.push_back(k.substr(0, k.size() - 2));
      }
    text += "## Flavour independence: c c̄ vs b b̄ parameters (z-scores)\n\n" +
            table(universality, Strings{"label"} + keys,
                  Strings{"configuration"} + heads,
                  Strings{""} + repeat(".1f", keys.size())) +
            "\n";
  }
  Tags all;
  for (const auto& r : ranking) all.push_back(r.str("tag", ""));
  const Rows overfit = overfitting_rows(sw.main, sw.cv, all);
  rep.add("overfitting", overfit);
  text +=
      "## Overfitting checks (physical set; MeV)\n\n" +
      table(with_tags(overfit, phys),
            {"label", "ccbar_fit_rms", "ccbar_loo_rms", "ccbar_lmo_rms",
             "ccbar_inflation_ratio", "bbar_fit_rms", "bbar_loo_rms",
             "bbar_lmo_rms", "bbar_inflation_ratio"},
            {"configuration", "fit RMS cc̄", "LOO cc̄", "LMO cc̄",
             "LOO infl. obs/exp cc̄", "fit RMS bb̄", "LOO bb̄", "LMO bb̄",
             "LOO infl. obs/exp bb̄"},
            {"", ".1f", ".1f", ".1f", ".2f", ".1f", ".1f", ".1f", ".2f"}) +
      "\n(LMO: leave-multiplet-out, every state of one (n, L) multiplet "
      "removed together; obs/exp: observed LOO/fit RMS ratio over the ratio "
      "√(Σ 1/(1−h_i)/(N−p)) expected for a correctly specified linearised "
      "model)\n\n";
  const Rows predictive = predictive_analysis(sw.main, phys);
  if (!predictive.empty()) {
    rep.add("predictive", predictive);
    text += "## Leave-one-out predictive density (physical set)\n\n" +
            table(predictive,
                  {"label", "elpd_ccbar", "elpd_bbar", "elpd",
                   "pseudo_bma_weight", "stacking_weight"},
                  {"configuration", "elpd c c̄", "elpd b b̄", "elpd",
                   "pseudo-BMA weight", "stacking weight"},
                  {"", ".2f", ".2f", ".2f", ".3f", ".3f"}) +
            "\n(elpd = Σ log N(y − μ⁽⁻ⁱ⁾; 0, σ_th⁽⁻ⁱ⁾² w² + σ_exp² + "
            "σ_par⁽⁻ⁱ⁾²) over the left-out states; floor and parametric error "
            "from the refit without the state)\n\n";
  }

  if (!predictive.empty() && !f2rows.empty() && !sw.floor.empty()) {
    using Weights = std::vector<std::pair<std::string, double>>;
    const auto weights = [&](const Rows& source, const std::string& key,
                             bool evidence) {
      Vec x(static_cast<Eigen::Index>(phys.size()));
      for (std::size_t i = 0; i < phys.size(); ++i) {
        const Value* r = row_with_tag(source, phys[i]);
        if (!r) throw std::runtime_error("weights: no row for " + phys[i]);
        x(static_cast<Eigen::Index>(i)) = cell_number(*r, key);
      }
      const Vec w = evidence ? evidence_weights(x) : ic_weights(x);
      Weights out;
      for (std::size_t i = 0; i < phys.size(); ++i)
        out.emplace_back(phys[i], w(static_cast<Eigen::Index>(i)));
      return out;
    };
    const auto from_predictive = [&](const std::string& key) {
      Weights out;
      for (const auto& t : phys) {
        const Value* r = row_with_tag(predictive, t);
        if (!r) throw std::runtime_error("weights: no predictive row for " + t);
        out.emplace_back(t, cell_number(*r, key));
      }
      return out;
    };
    const std::vector<WeightSet> sets{
        {"AIC (10 MeV)", weights(frows, "aic", false)},
        {"AICc (" + FL + ")", weights(f2rows, "aicc", false)},
        {"BIC (" + FL + ")", weights(f2rows, "bic", false)},
        {"evidence (" + FL + ")", weights(f2rows, "lnz", true)},
        {"pseudo-BMA", from_predictive("pseudo_bma_weight")},
        {"stacking", from_predictive("stacking_weight")}};
    Rows wrows;
    for (std::size_t i = 0; i < phys.size(); ++i) {
      Value r = Value::object();
      r.set("tag", phys[i]).set("label", label_of(phys[i]));
      for (const auto& s : sets) r.set(s.name, s.weights[i].second);
      wrows.push_back(std::move(r));
    }
    for (const auto& s : sets) rep.weight_names.push_back(s.name);
    const auto total = [&](const Value& r) {
      double s = 0;
      for (const auto& k : rep.weight_names) s += cell_number(r, k);
      return s;
    };
    std::stable_sort(
        wrows.begin(), wrows.end(),
        [&](const Value& a, const Value& b) { return total(a) > total(b); });
    rep.add("model_weights", wrows);
    text += "## Model weights over the physical set, by criterion\n\n" +
            table(wrows, Strings{"label"} + rep.weight_names,
                  Strings{"configuration"} + rep.weight_names,
                  Strings{""} + repeat(".3f", sets.size())) +
            "\n";
    Weights equal;
    for (const auto& t : phys) equal.emplace_back(t, 1.0 / phys.size());
    const std::vector<WeightSet> averages{{"AICc", sets[1].weights},
                                          {"pBMA", sets[4].weights},
                                          {"stack", sets[5].weights},
                                          {"equal", equal}};
    const Rows averaged = averaged_predictions(sw.main, averages);
    rep.add("averaged_predictions", averaged);
    Strings keys{"state", "pdg"}, heads{"state", "PDG"};
    for (const auto& s : averages) rep.average_names.push_back(s.name);
    for (const auto& s : rep.average_names) {
      keys.push_back(s + "_diff");
      heads.push_back(s + ": avg − PDG");
    }
    for (const auto& s : rep.average_names) {
      keys.push_back(s + "_unc");
      heads.push_back(s + ": ±");
    }
    keys.push_back("AICc_spread");
    heads.push_back("model spread (AICc)");
    text +=
        "## Model-averaged predictions (physical set; MeV)\n\n" +
        table(averaged, keys, heads,
              Strings{"", ".1f"} + repeat(".1f", 2 * averages.size() + 1)) +
        "\n(± = Burnham–Anderson unconditional error: Σ w √(σ² + (x − x̄)²), "
        "σ² = σ_th² + σ_par² + σ_num²)\n\n";

    const auto score = [&](const std::string& name,
                           const std::function<double(const std::string&)>& f) {
      Criterion c{name, {}};
      for (const auto& t : phys) c.score.emplace_back(t, f(t));
      return c;
    };
    const auto of = [&](const Rows& source, const std::string& t,
                        const std::string& key) {
      const Value* r = row_with_tag(source, t);
      if (!r) throw std::runtime_error("criteria: no row for " + t);
      return cell_number(*r, key);
    };
    const auto both = [&](const Rows& source, const std::string& t,
                          const std::string& key) {
      return std::hypot(of(source, t, "ccbar_" + key),
                        of(source, t, "bbar_" + key));
    };
    const std::vector<Criterion> criteria{
        score("σ_th (iterated)",
              [&](const auto& t) { return of(ranking, t, "score"); }),
        score("AIC 10", [&](const auto& t) { return of(frows, t, "aic"); }),
        score("AICc 10", [&](const auto& t) { return of(frows, t, "aicc"); }),
        score("BIC 10", [&](const auto& t) { return of(frows, t, "bic"); }),
        score("−ln Z 10", [&](const auto& t) { return -of(frows, t, "lnz"); }),
        score("AIC " + FL, [&](const auto& t) { return of(f2rows, t, "aic"); }),
        score("AICc " + FL,
              [&](const auto& t) { return of(f2rows, t, "aicc"); }),
        score("BIC " + FL, [&](const auto& t) { return of(f2rows, t, "bic"); }),
        score("−ln Z " + FL,
              [&](const auto& t) { return -of(f2rows, t, "lnz"); }),
        score("LOO RMS",
              [&](const auto& t) { return both(ranking, t, "loo_rms"); }),
        score("LMO RMS",
              [&](const auto& t) { return both(overfit, t, "lmo_rms"); }),
        score("−elpd LOO",
              [&](const auto& t) { return -of(predictive, t, "elpd"); }),
        score("above-thr. RMS",
              [&](const auto& t) { return both(ranking, t, "pred_rms"); }),
        score("|B_c − PDG|", [&](const auto& t) {
          return std::fabs(of(ranking, t, "bc_diff"));
        })};
    rep.agreement = criteria_agreement(criteria);
    const Strings& names = rep.agreement.names;
    Rows tau;
    for (std::size_t i = 0; i < names.size(); ++i) {
      Value r = Value::object();
      r.set("criterion", names[i]);
      for (std::size_t j = 0; j < names.size(); ++j)
        r.set(names[j], rep.agreement.tau(static_cast<Eigen::Index>(i),
                                          static_cast<Eigen::Index>(j)));
      tau.push_back(std::move(r));
    }
    rep.add("criteria_tau", tau);
    Rows winners;
    for (const auto& c : criteria) {
      auto order = c.score;
      std::stable_sort(order.begin(), order.end(),
                       [](const auto& a, const auto& b) {
                         const auto key = [](double v) {
                           return std::isfinite(v) ? v : kInf;
                         };
                         return key(a.second) < key(b.second);
                       });
      Value r = Value::object();
      r.set("criterion", c.name);
      const char* places[] = {"first", "second", "third"};
      for (std::size_t k = 0; k < 3; ++k)
        r.set(places[k],
              k < order.size() ? label_of(order[k].first) : std::string());
      winners.push_back(std::move(r));
    }
    rep.add("criteria_winners", winners);
    text += "## Criteria compared: Kendall τ over the physical set (" +
            std::to_string(rep.agreement.used.size()) + " models)\n\n" +
            table(tau, Strings{"criterion"} + names, Strings{""} + names,
                  Strings{""} + repeat(".2f", names.size())) +
            "\n" +
            table(winners, {"criterion", "first", "second", "third"},
                  {"criterion", "1st", "2nd", "3rd"}, {"", "", "", ""}) +
            "\n";
  }

  for (const auto& [name, title] :
       {std::pair<std::string, std::string>{"joint", "one string tension b"},
        {"joint2", "b and the flavour-independent coupling or smearing"}}) {
    const Rows j =
        joint_rows(sw.main, name == "joint" ? sw.joint : sw.joint2, phys);
    if (j.empty()) continue;
    rep.add(name, j);
    const auto offset = [&](const char* key) {
      std::vector<double> x;
      for (double v : column(j, key))
        if (!std::isnan(v)) x.push_back(std::fabs(v));
      return median(x);
    };
    text += "## Joint c c̄ + b b̄ fit: " + title +
            "\n\nEach system keeps its floor, solved from its own share of the "
            "degrees of freedom (N_s − Σ leverages). Universality: χ²(joint) − "
            "χ²(separate) at the separate floors ~ χ²_k for k shared "
            "parameters. B_c: from the separate and the joint parameters.\n\n" +
            table(j,
                  {"label", "shared", "b_c", "b_b", "b_joint", "b_joint_err",
                   "dchi2", "p", "floor_c_sep", "floor_c", "floor_b_sep",
                   "floor_b", "bc_sep", "bc_joint"},
                  {"configuration", "shared", "b c c̄", "b b b̄", "b joint", "±",
                   "Δχ²", "p", "σ_th cc̄ sep.", "joint", "σ_th bb̄ sep.", "joint",
                   "B_c − PDG sep.", "joint"},
                  {"", "", ".4f", ".4f", ".4f", ".4f", ".2f", ".3g", ".2f",
                   ".2f", ".2f", ".2f", ".0f", ".0f"}) +
            "\n(b in GeV², floors and B_c in MeV. Universality rejected at 5 % "
            "in " +
            std::to_string(count_below(j, "p", 0.05)) + " of " +
            std::to_string(j.size()) + "; median |B_c − PDG| " +
            num("%.0f", offset("bc_sep")) + " MeV separate, " +
            num("%.0f", offset("bc_joint")) + " MeV joint.)\n\n";
  }

  const Rows massw = mass_width_rows(sw.main, sw.widths, phys);
  if (!massw.empty()) {
    rep.add("mass_width_fit", massw);
    text +=
        "## Masses and widths fitted together (study)\n\n"
        "The measured widths of the fitted states added to the χ² with "
        "their experimental and theory errors (fixed); the mass floor "
        "iterated on the mass block (leverage share). The selection uses "
        "the mass-only fits, with the widths as a held-out benchmark, so "
        "that the masses are not traded for the widths; this table shows "
        "what the widths would pull.\n\n" +
        table(massw,
              {"label", "system", "floor_mass_only", "floor_combined",
               "chi2w_n", "p_w", "shift_par", "shift"},
              {"configuration", "system", "σ_th masses only (MeV)",
               "with widths", "χ²/N widths", "p", "largest shift", "(σ)"},
              {"", "", ".2f", ".2f", ".2f", ".3g", "", ".2f"}) +
        "\n";
  }

  Tags wtags{selected};
  for (const auto& t : phys)
    if (t != selected && wtags.size() < 4) wtags.push_back(t);
  const Rows shown_widths = width_rows(sw.main, wtags);
  if (!shown_widths.empty()) {
    rep.add("widths", width_rows(sw.main, phys));
    auto c = columns(
        {"label", "state", "process", "lo", "nlo", "nlo_err_par", "nlo_err_th",
         "nlo_lo", "nlo_hi", "pdg", "pdg_err", "derived", "pull"},
        {"configuration", "state", "process", "LO", "NLO", "± par", "± th",
         "band lo", "band hi", "PDG", "±", "*", "pull"},
        {"", "", "", ".3f", ".3f", ".3f", ".3f", ".3f", ".3f", ".3f", ".3f", "",
         ".2f"});
    c[11].custom = [](const Value* v) {
      const bool derived =
          v && !v->is_null() &&
          (v->type() == Value::Type::Bool ? v->boolean() : v->number() != 0);
      return std::string(derived ? "*" : "");
    };
    text +=
        "## Annihilation widths (" + kind +
        ", then the three lowest floors of the physical set; keV)\n\n"
        "LO: Van Royen–Weisskopf (vector states: |R_S(0) − "
        "5R″_D(0)/(2√2 m²)|², so the S–D mixed ψ(3770) is included). NLO: × "
        "one-loop QCD factor with the MS-bar α_s at μ = M/2 (band μ = M/4 … "
        "M); the series converges poorly in charmonium. PDG values marked * "
        "are summary-table branching fraction × total width.\n\n" +
        md_table(shown_widths, c) + "\n";
    const Rows ratios = width_ratio_rows(sw.main, phys);
    rep.add("width_ratios", ratios);
    text +=
        "### Width ratios: the wave functions without normalisation\n\n" +
        table(with_tags(ratios, wtags),
              {"label", "ratio", "model_lo", "model_nlo", "pdg", "pdg_err"},
              {"configuration", "ratio", "model LO", "model NLO", "PDG", "±"},
              {"", "", ".3f", ".3f", ".3f", ".3f"}) +
        "\n";
  }

  const Rows spin = spin_structure_rows(sw.main, phys);
  rep.add("spin_structure", spin);
  const Rows masses = quark_mass_rows(sw.main, sw.joint, phys, pdg);
  const Rows tension = string_tension_rows(sw.main, sw.joint, phys);
  const Value& reference = need_run(sw.main, selected);
  const Rows waves = wavefunction_check(reference);
  rep.add("wavefunction_check", waves);
  const Mixing mixing = mixing_angle(reference);
  const Rows origin = origin_ratio_rows(sw.main, phys, pdg);
  rep.add("origin_ratio", origin);
  text +=
      "## Validity audit\n\n"
      "Physics against references the fits never saw, and the wave "
      "functions rebuilt from their logged parameters alone (" +
      kind + ", " + label_of(selected) + "). Failures are kept.\n\n";
  for (const auto& line :
       validity_summary(spin, masses, tension, waves, mixing, origin))
    text += "- " + line + "\n";
  text +=
      "\nSpin structure per model (MeV; ρ = (M₂ − M₁)/(M₁ − M₀); cog − h: "
      "the 1P centre of gravity minus the ¹P₁ state, zero for a contact "
      "spin-spin force at first order):\n\n" +
      table(spin,
            {"label", "system", "spin", "hf1_model", "hf1_model_err", "hf1_pdg",
             "hf2_model", "hf2_model_err", "hf2_pdg", "rho_model",
             "rho_model_err", "rho_pdg", "cog_h_model", "cog_h_model_err",
             "cog_h_pdg"},
            {"configuration", "system", "spin", "1S hf", "±", "PDG", "2S hf",
             "±", "PDG", "ρ", "±", "PDG", "cog − h", "±", "PDG"},
            {"", "", "", ".1f", ".1f", ".1f", ".1f", ".1f", ".1f", ".2f", ".2f",
             ".2f", ".1f", ".1f", ".2f"}) +
      "\n(± = parametric error of the model value, from the prediction "
      "covariance; the theory error of a splitting is not included)\n\n";

  const Rows limits = limits_rows(sw.main, phys);
  if (!limits.empty()) {
    rep.add("limits_states", limits);
    const Strings cols{"system",  "bin",           "states",
                       "fitted",  "n_below",       "rms_below_MeV",
                       "n_above", "rms_above_MeV", "rms_floor_MeV"};
    const Strings formats{"", "", "d", "d", "d", ".1f", "d", ".1f", ".1f"};
    const auto heads = [](const std::string& variable) {
      return Strings{"system",     variable,     "states",
                     "fitted",     "below thr.", "RMS (MeV)",
                     "above thr.", "RMS (MeV)",  "floor (MeV)"};
    };
    text +=
        "## Limits of the potential description (physical set, " +
        std::to_string(phys.size()) +
        " models)\n\nOut-of-sample model − PDG (exact LOO miss for a fitted "
        "state, the prediction otherwise), split at the open-flavour "
        "threshold. RMS per model, median over models; state counts are "
        "distinct states.\n\nIn bins of the rms radius:\n\n" +
        table(binned_residuals(limits, "r_rms_fm",
                               {0, 0.4, 0.6, 0.8, 1.0, 1.25, 2.0}),
              cols, heads("r_rms (fm)"), formats) +
        "\nIn bins of ⟨v²⟩:\n\n" +
        table(binned_residuals(limits, "v2", {0, 0.1, 0.2, 0.25, 0.3, 0.5}),
              cols, heads("⟨v²⟩"), formats) +
        "\n(lattice string breaking: r_c ≈ " + num("%g", kStringBreakingFm) +
        " fm, Bali et al., PRD 71, 114513 (2005))\n\n";
  }
  if (!sw.shape.empty()) {
    const Rows shapes =
        floor_study_rows(sw.main, sw.cv, sw.shape, phys, kShapes);
    rep.add("floor_shapes", shapes);
    text +=
        "## State-dependent theory floor (physical set)\n\n"
        "Shapes from the reference model, frozen and shared by every model; "
        "selection by LOO and LMO predictive density of the fitted states "
        "(fixed in advance). ↑/↓: models whose paired difference from the "
        "uniform floor exceeds +2 / −2 standard errors. The rms pull above "
        "threshold is reported only.\n\n" +
        table(floor_study_summary(shapes),
              {"shape", "models", "elpd_loo", "loo_up", "loo_down", "elpd_lmo",
               "lmo_up", "lmo_down", "above_pull_rms_median"},
              {"floor shape", "models", "Σ elpd LOO", "↑", "↓", "Σ elpd LMO",
               "↑", "↓", "median rms pull above threshold"},
              {"", "d", ".1f", "d", "d", ".1f", "d", "d", ".2f"}) +
        "\n";
  }
  if (!sw.rel.empty()) {
    const Rows rel = rel_rows(sw.main, sw.cv, sw.rel);
    rep.add("semirelativistic", rel);
    text +=
        "## Semi-relativistic kinetic energy √(p²+m²) − m (A/B, running "
        "couplings)\n\n" +
        table(rel,
              {"label", "nr_ccbar_floor", "rel_ccbar_floor", "d_ccbar",
               "se_ccbar", "nr_bbar_floor", "rel_bbar_floor", "d_bbar",
               "se_bbar", "nr_ccbar_pred", "rel_ccbar_pred", "nr_bbar_pred",
               "rel_bbar_pred", "nr_bc", "rel_bc", "rel_ccbar_n", "rel_bbar_n"},
              {"configuration", "σ_th cc̄ NR", "rel", "Δelpd cc̄", "±",
               "σ_th bb̄ NR", "rel", "Δelpd bb̄", "±", "above cc̄ NR", "rel",
               "above bb̄ NR", "rel", "B_c NR", "rel", "n cc̄", "n bb̄"},
              {"", ".1f", ".1f", ".1f", ".1f", ".1f", ".1f", ".1f", ".1f",
               ".1f", ".1f", ".1f", ".1f", ".0f", ".0f", "d", "d"}) +
        "\n(MeV; Δelpd: LOO + LMO predictive density, rel − NR, summed per "
        "state, with its standard error over states; n: nested basis size "
        "meeting 0.1 MeV)\n\n";
  }

  const Rows nested = nested_rows(sw.nested);
  if (!nested.empty()) {
    rep.add("nested_convergence", nested);
    Strings bad;
    double rise = -kInf;
    for (const auto& r : nested) {
      const double chosen = cell_number(r, "chosen");
      if (chosen == 0 || chosen > 37)
        bad.push_back(r.str("label", "") + " " + r.str("system", ""));
      rise = std::max(rise, cell_number(r, "rise_MeV"));
    }
    text +=
        "## Basis size: nested convergence (all configurations)\n\n" +
        std::to_string(nested.size()) +
        " system fits. Largest change of any state, fitted or predicted, at "
        "each doubling (MeV), worst case over all fits:\n\n";
    for (const auto& [n0, n1] :
         {std::pair<int, int>{10, 19}, {19, 37}, {37, 73}, {73, 145}}) {
      const std::string key = "d" + std::to_string(n0);
      const auto value = [&](const Value& r) {
        return r.find(key) ? cell_number(r, key) : 0.0;
      };
      const Value* k = &nested[0];
      for (const auto& r : nested)
        if (value(r) > value(*k)) k = &r;
      text += "- n = " + std::to_string(n0) + " → " + std::to_string(n1) +
              ": " + num("%.4g", cell_number(*k, key)) + " MeV (" +
              k->str("label", "") + ", " + k->str("system", "") + ", " +
              k->str("w" + std::to_string(n0), "") + ")\n";
    }
    text += "\nn = 37 meets the 0.1 MeV target in " +
            std::to_string(nested.size() - bad.size()) + " of " +
            std::to_string(nested.size()) + " fits" +
            (bad.empty() ? "" : ": not in " + joined(bad, ", ")) +
            ". Largest rise of a level along the sequence (dropped "
            "near-dependent functions): " +
            num("%.4f", rise) + " MeV.\n\n";
  }
  rep.markdown = std::move(text);
  Tags all_models;
  for (const auto& r : ranking) all_models.push_back(r.str("tag", ""));
  rep.states = state_rows(sw.main, sw.apriori, all_models, rep.physical);
  rep.states_markdown = states_markdown(rep.states, rep.selected);
  if (!sw.apriori.empty() || !sw.apriori_half.empty() ||
      !sw.apriori_double.empty())
    add_apriori(sw, pdg_path, rep);
  return rep;
}

void write_report(const Report& report, const std::string& out) {
  fs::create_directories(out + "/data");
  const auto write = [](const std::string& path, const std::string& text) {
    std::ofstream f(path, std::ios::binary);
    f << text;
    if (!f) throw std::runtime_error("cannot write " + path);
  };
  for (const auto& [name, rows] : report.tables)
    if (!rows.empty()) write(out + "/data/" + name + ".csv", to_csv(rows));
  write(out + "/tables.md", report.markdown);
  write(out + "/data/states.csv", to_csv(report.states));
  write(out + "/states.md", report.states_markdown);
  if (!report.apriori_markdown.empty())
    write(out + "/apriori.md", report.apriori_markdown);
}

}  // namespace qgem::analysis
