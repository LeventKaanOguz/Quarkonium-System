#pragma once
// From the run records of the sweeps to the rows of the report's tables. Every
// row is a JSON object; its members are the columns of the CSV file.
#include <array>
#include <optional>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

#include "analysis/records.hpp"
#include "api/value.hpp"
#include "core/types.hpp"

namespace qgem::analysis {

using Rows = std::vector<api::Value>;
using Tags = std::vector<std::string>;

// ---- reading a record
/// The system of a record; throws if it is not there.
const api::Value& need_system(const api::Value& record, std::string_view name);
/// The record of `tag`; throws if it is not there.
const api::Value& need_run(const Records& runs, std::string_view tag);
const api::Value* find_run(const Records& runs, const std::string& tag);
/// A JSON array of numbers (null: NaN).
std::vector<double> numbers_of(const api::Value& array);
Mat matrix_of(const api::Value& array);
/// Position of a parameter in analysis.names; -1 if absent.
int name_index(const api::Value& analysis, const std::string& name);

// ---- the tables
/// One row per configuration, ordered by the combined theory floor.
Rows summarize(const Records& runs);
/// The physical set of those rows: c = 0, spin terms on, not degenerate, one
/// configuration per distinct fit.
Tags physical_tags(const Rows& rows, const Records& main);

Rows overfitting_rows(const Records& main, const Records& cv, const Tags& tags);
Rows identifiability_rows(const Records& main, const Rows& summary);
Rows universality_rows(const Records& main, const Tags& tags);
Rows residual_structure_rows(const Records& main, const Tags& tags);
Rows cv_rows(const Records& cv, const Tags& tags);
Rows bgrid_rows(const Records& bgrid);
/// Fixed floor: chi^2, information criteria, evidence and their weights.
Rows floor_analysis(const Records& runs);
Rows nested_tests(const Rows& floor_rows);
Rows minuit_analysis(const Records& main, const Records& lm,
                     const Records& minuit);
Rows error_methods(const Records& stats, const Records& minuit);
Rows nested_rows(const Records& nested);
/// All the sweeps given must use one basis; its (n, r1, rmax).
std::array<double, 3> check_basis(
    const std::vector<std::pair<std::string, const Records*>>& sweeps);

// ---- held-out predictions
struct Point {
  std::string system, kind, label;
  double miss = 0, sd = 0;  ///< GeV; NaN if undetermined
  int nu_left = 0;
  double t = 0, logdens = 0;  ///< set by scored()
};
/// kind: "loo" (leave one out) or "lmo" (leave one multiplet out).
std::vector<Point> held_out_points(const api::Value& run,
                                   const std::string& system,
                                   const std::string& kind);
/// The points with a finite miss and sd, with t and the log density.
std::vector<Point> scored(const std::vector<Point>& points);

Rows predictive_analysis(const Records& main, const Tags& tags);

/// Weights of the models, by name, in the order of the tags.
struct WeightSet {
  std::string name;
  std::vector<std::pair<std::string, double>> weights;  ///< tag, weight
};
Rows averaged_predictions(const Records& main,
                          const std::vector<WeightSet>& sets);

/// Kendall's tau between every pair of criteria (lower score is better).
struct Criterion {
  std::string name;
  std::vector<std::pair<std::string, double>> score;  ///< tag, score
};
struct Agreement {
  std::vector<std::string> names;
  Mat tau;
  Tags used;
};
Agreement criteria_agreement(const std::vector<Criterion>& criteria);

/// Whether two fits of a system carry the same widths (at leading order): a
/// stored run made before a change of the width code is recognised by them.
bool widths_agree(const api::Value* a, const api::Value* b, double rtol = 1e-4);

std::string ic_markdown(const Rows& floor_rows);
std::string wilks_summary(const Rows& tests, const std::string& floor);
std::string error_summary(const Rows& error_rows);

Rows gof_rows(const Records& main, const Records& floor0, const Tags& tags);
Rows calibration_rows(const Records& main, const Records& cv, const Tags& tags);
inline const std::array<const char*, 3> kScalingLaws{"uniform", "v2", "p4"};
Rows scaling_rows(const Records& main, const Tags& tags);
Rows limits_rows(const Records& runs, const Tags& tags);
Rows binned_residuals(const Rows& rows, const std::string& key,
                      const std::vector<double>& edges);
Rows floor_study_rows(const Records& base, const Records& base_cv,
                      const Records& shapes_runs, const Tags& tags,
                      const std::vector<std::string>& shapes);
Rows floor_study_summary(const Rows& rows);
Rows rel_rows(const Records& base, const Records& base_cv, const Records& rel);
Rows truncation_rows(const Records& main, const Tags& tags);
Rows joint_rows(const Records& main, const Records& joint, const Tags& tags);
Rows width_rows(const Records& main, const Tags& tags);
Rows width_ratio_rows(const Records& main, const Tags& tags);
Rows common_floor_rows(const Records& floor2, const Tags& tags);
/// The decay benchmark of the fits in `main`; the posterior predictive p of
/// `stats` is given only if its widths are those of the fit in `reference`.
Rows decay_rows(const Records& main, const Records& stats, const Tags& tags,
                const Records& reference);
Rows bayes_rows(const Records& stats, const Tags& tags);
Rows mass_width_rows(const Records& main, const Records& widths,
                     const Tags& tags);

}  // namespace qgem::analysis
