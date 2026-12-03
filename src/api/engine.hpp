#pragma once
// The one entry point of the engine: a request object in, a result object out.
// The command line (`qs run`), the C interface (capi/qs.h) and every language
// binding go through it; the result carries the request, so any result can be
// replayed. Tasks: version, models, potential, spectrum (N = 2, every partial
// wave), system (N = 2..5, L = 0 correlated Gaussians), fit.
// Request schema: docs/API.md.
#include <string>

#include "api/value.hpp"

namespace qgem::api {

const char* version();

/// Throws std::exception on a bad request.
Value run(const Value& request);

/// Never throws: {"ok": false, "error": ...} on failure.
std::string run_text(const std::string& request) noexcept;

}  // namespace qgem::api
