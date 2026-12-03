#include "analysis/markdown.hpp"

#include <algorithm>
#include <charconv>
#include <cmath>
#include <cstdio>
#include <limits>
#include <stdexcept>

namespace qgem::analysis {

using api::Value;

namespace {
constexpr double kNaN = std::numeric_limits<double>::quiet_NaN();
const char* const kDash = "\xe2\x80\x93";  // en dash

std::string shortest(double v) {
  char buf[64];
  const auto r = std::to_chars(buf, buf + sizeof buf, v);
  return std::string(buf, r.ptr);
}

std::string format_value(const Value* v, const std::string& format) {
  if (!v || v->is_null()) return kDash;
  switch (v->type()) {
    case Value::Type::String:
      return v->str();
    case Value::Type::Bool:
      return v->boolean() ? "True" : "False";
    case Value::Type::Number: {
      const double x = v->number();
      if (!std::isfinite(x)) return kDash;
      if (format.empty()) return shortest(x);
      if (format == "d") return num("%.0f", x);
      return num(("%" + format).c_str(), x);
    }
    default:
      throw std::invalid_argument("markdown: a list in a table cell");
  }
}
}  // namespace

std::string num(const char* format, double v) {
  if (std::isnan(v)) return "nan";
  char buf[512];
  std::snprintf(buf, sizeof buf, format, v);
  return buf;
}

double rms(const std::vector<double>& x) {
  double s = 0;
  int n = 0;
  for (double v : x)
    if (std::isfinite(v)) {
      s += v * v;
      ++n;
    }
  return n ? std::sqrt(s / n) : kNaN;
}

double median(std::vector<double> x) {
  if (x.empty() ||
      std::any_of(x.begin(), x.end(), [](double v) { return std::isnan(v); }))
    return kNaN;
  std::sort(x.begin(), x.end());
  const std::size_t n = x.size();
  return n % 2 ? x[n / 2] : 0.5 * (x[n / 2 - 1] + x[n / 2]);
}

double finite_median(const std::vector<double>& x) {
  std::vector<double> y;
  for (double v : x)
    if (std::isfinite(v)) y.push_back(v);
  return median(std::move(y));
}

double cell_number(const Value& row, const std::string& key) {
  const Value* v = row.find(key);
  if (!v) return kNaN;
  if (v->type() == Value::Type::Number) return v->number();
  if (v->type() == Value::Type::Bool) return v->boolean() ? 1 : 0;
  return kNaN;
}

std::string md_table(const std::vector<Value>& rows,
                     const std::vector<Column>& cols) {
  std::string s = "|", rule = "|";
  for (std::size_t i = 0; i < cols.size(); ++i) {
    s += (i ? "| " : " ") + cols[i].head + " ";
    rule += i ? "|---" : "---";
  }
  s += "|\n" + rule + "|\n";
  for (const auto& r : rows) {
    s += "|";
    for (std::size_t i = 0; i < cols.size(); ++i) {
      const Value* v = r.find(cols[i].key);
      s += (i ? "| " : " ") +
           (cols[i].custom ? cols[i].custom(v)
                           : format_value(v, cols[i].format)) +
           " ";
    }
    s += "|\n";
  }
  return s;
}

std::vector<Column> columns(const std::vector<std::string>& keys,
                            const std::vector<std::string>& heads,
                            const std::vector<std::string>& formats) {
  if (keys.size() != heads.size() || keys.size() != formats.size())
    throw std::invalid_argument("markdown: " + std::to_string(keys.size()) +
                                " keys, " + std::to_string(heads.size()) +
                                " heads, " + std::to_string(formats.size()) +
                                " formats");
  std::vector<Column> out;
  for (std::size_t i = 0; i < keys.size(); ++i)
    out.push_back({keys[i], heads[i], formats[i]});
  return out;
}

}  // namespace qgem::analysis
