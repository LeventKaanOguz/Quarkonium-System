#pragma once
// The states of every model, one row each: J^PC, datum, model value, both
// errors (declared sigma_th, Paule-Mandel sigma_PM), both pulls and the
// convergence flag of the fit.
#include <string>

#include "analysis/records.hpp"
#include "analysis/tables.hpp"

namespace qgem::analysis {

/// One row per configuration (in the order of `tags`), system and state of the
/// main sweep. sigma_th is the declared (truncation) error pooled over the A
/// and B models of `physical`; it and the pull at it are empty when those
/// models do not give it, or the a-priori sweep has not been run. Records of
/// version 1 (v1.x) carry no J^PC, sigma_PM or flag: J^PC follows from the
/// channel, sigma_PM is the iterated floor of the main sweep.
Rows state_rows(const Records& main, const Records& apriori, const Tags& tags,
                const Tags& physical);

/// The table of one model as Markdown.
std::string states_markdown(const Rows& rows, const std::string& tag);

}  // namespace qgem::analysis
