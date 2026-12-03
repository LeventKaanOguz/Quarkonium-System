#include "capi/qs.h"

#include <cstdlib>
#include <cstring>
#include <limits>
#include <stdexcept>
#include <string>

#include "api/engine.hpp"
#include "api/model.hpp"

using qgem::api::Value;

namespace {
thread_local std::string last_error;
constexpr double kNaN = std::numeric_limits<double>::quiet_NaN();

const char* need(const char* s) {
  if (!s) throw std::invalid_argument("null string");
  return s;
}

template <class F, class T>
T guarded(F&& f, T failed) noexcept {
  try {
    last_error.clear();
    return f();
  } catch (const std::exception& e) {
    try {
      last_error = e.what();
    } catch (...) {
    }
  } catch (...) {
  }
  return failed;
}

Value meson_request(const char* task, const char* model_json, char quark,
                    char antiquark) {
  Value req = Value::object();
  req.set("task", task)
      .set("model", Value::parse(need(model_json)))
      .set("particles", Value(Value::Array{std::string(1, quark),
                                           std::string(1, antiquark) + "~"}));
  return req;
}
}  // namespace

extern "C" {

const char* qs_version(void) { return qgem::api::version(); }

char* qs_run(const char* request_json) {
  const std::string out = qgem::api::run_text(request_json ? request_json : "");
  char* p = static_cast<char*>(std::malloc(out.size() + 1));
  if (p) std::memcpy(p, out.c_str(), out.size() + 1);
  return p;
}

void qs_free(char* result) { std::free(result); }

const char* qs_last_error(void) { return last_error.c_str(); }

double qs_potential(const char* model_json, char quark, char antiquark, int S,
                    double r) {
  return guarded(
      [&] {
        if (S != 0 && S != 1) throw std::invalid_argument("S: 0 or 1");
        Value req = meson_request("potential", model_json, quark, antiquark);
        req.set("r", Value(Value::Array{r}));
        const Value out = qgem::api::run(req);
        const Value& res = out.at("result");
        return res.at("central_GeV").items().at(0).number() +
               (S == 0 ? -0.75 : 0.25) *
                   res.at("spin_coefficient_GeV").items().at(0).number();
      },
      kNaN);
}

double qs_meson_mass(const char* model_json, char quark, char antiquark, int L,
                     int S, int n) {
  return guarded(
      [&] {
        if (L < 0 || L > 6 || (S != 0 && S != 1) || n < 0)
          throw std::invalid_argument("0 <= L <= 6, S = 0 or 1, n >= 0");
        Value req = meson_request("spectrum", model_json, quark, antiquark);
        req.set("L_max", L).set("levels", n + 1);
        const Value out = qgem::api::run(req);
        for (const Value& s : out.at("result").at("states").items())
          if (s.at("L").integer() == L && s.at("S").integer() == S &&
              s.at("J").integer() == L + S && s.at("n").integer() == n)
            return s.at("mass_GeV").number();
        throw std::runtime_error("no such state");
      },
      kNaN);
}

int qs_system_masses(const char* request_json, double* masses, int capacity) {
  return guarded(
      [&] {
        if (!masses || capacity < 1)
          throw std::invalid_argument("masses: a buffer of capacity >= 1");
        const Value req = Value::parse(need(request_json));
        if (req.at("task").str() != "system")
          throw std::invalid_argument("qs_system_masses: a system request");
        const Value out = qgem::api::run(req);
        const auto& levels = out.at("result").at("levels").items();
        int n = 0;
        for (; n < capacity && n < static_cast<int>(levels.size()); ++n)
          masses[n] = levels[n].at("mass_GeV").number();
        return n;
      },
      -1);
}

}  // extern "C"
