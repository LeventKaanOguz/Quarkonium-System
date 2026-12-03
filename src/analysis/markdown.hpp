#pragma once
// Numbers, medians and Markdown tables of the report.
#include <functional>
#include <string>
#include <vector>

#include "api/value.hpp"

namespace qgem::analysis {

/// printf of one double.
std::string num(const char* format, double v);

/// sqrt(mean x^2) of the finite values; NaN if there are none.
double rms(const std::vector<double>& x);
/// Mean of the two middle values for an even count; NaN if empty or any NaN.
double median(std::vector<double> x);
/// The median of the finite values; NaN if there are none.
double finite_median(const std::vector<double>& x);

/// The member `key` of a row as a number (absent, null or text: NaN).
double cell_number(const api::Value& row, const std::string& key);

/// How a column is written: a printf conversion such as ".2f", "+.2f", ".3g",
/// "d"; "" for text; or a function of the value.
struct Column {
  std::string key, head, format;
  std::function<std::string(const api::Value*)> custom = {};
};

/// A Markdown table; a missing or non-finite number is an en dash.
std::string md_table(const std::vector<api::Value>& rows,
                     const std::vector<Column>& columns);

/// Columns from the three parallel lists of keys, headings and formats.
std::vector<Column> columns(const std::vector<std::string>& keys,
                            const std::vector<std::string>& heads,
                            const std::vector<std::string>& formats);

}  // namespace qgem::analysis
