#pragma once
// The run records of a sweep (results/<sweep>/<tag>.json), the list of model
// configurations, the physical set and the declared mass errors.
#include <array>
#include <map>
#include <string>
#include <vector>

#include "api/value.hpp"

namespace qgem::analysis {

inline constexpr std::array<const char*, 2> kSystems{"ccbar", "bbar"};

/// tag (file name without .json) -> record
using Records = std::map<std::string, api::Value>;

/// Every *.json of a directory; an unreadable file is an error.
Records load_records(const std::string& directory);

/// The system of a record called `name`; nullptr if absent.
const api::Value* system_of(const api::Value& record, const std::string& name);
/// The number at `key`; NaN if absent or null.
double number_or_nan(const api::Value& v, const std::string& key);
/// Python's truth value of the member `key` (absent: false).
bool truthy(const api::Value& v, const std::string& key);

/// Runs stored one per (configuration, system), "<tag>-ccbar" and
/// "<tag>-bbar", merged into one record per configuration.
Records merge_systems(const Records& runs);

struct Configuration {
  std::string tag;
  std::vector<std::string> args;  ///< of the qgem command line
};
/// Every model the command line allows, in the order of the sweeps.
std::vector<Configuration> configurations();
/// Human label of a configuration tag, e.g. "A GI run +c".
std::string label_of(const std::string& tag);

/// The records in the order of their file names ("<tag>.json" compared as
/// text, so "x-s" comes before "x"; a merged record: the first of its files).
std::vector<std::pair<std::string, const api::Value*>> in_file_order(
    const Records& runs);

/// A configuration whose fit equals that of its modified-GI "-s" form (floors
/// equal to 1e-5 in both systems), both being in `tags`.
bool duplicate_fit(const Records& main, const std::string& tag,
                   const std::vector<std::string>& tags);

/// The physical set: c = 0, spin terms on, Fisher matrix not degenerate in
/// either system (read from the main sweep), without duplicate fits.
std::vector<std::string> physical_set(const Records& main);

struct Floor {
  double value = 0, lo = 0, hi = 0;  ///< MeV; lo, hi: the 68 % interval
};
/// The Paule-Mandel error of the masses pooled over `tags`, per system (MeV).
std::array<double, 2> pooled_floors(const Records& main,
                                    const std::vector<std::string>& tags);
/// The a-priori (truncation) error pooled over the A/B models of `tags`.
std::array<Floor, 2> apriori_floors(const Records& main,
                                    const std::vector<std::string>& tags);

/// Rows (objects) as CSV: the union of the keys in order, numbers with
/// "%.<digits>g", null as an empty field, arrays joined by "; ", objects as
/// "key: %.2f" joined by "; ".
std::string to_csv(const std::vector<api::Value>& rows, int digits = 6);
/// The rows of a CSV file written by to_csv; every field as text.
std::vector<api::Value> read_csv(const std::string& path);

}  // namespace qgem::analysis
