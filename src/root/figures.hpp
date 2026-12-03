#pragma once
// The figures of the report and the ROOT file of the main sweep (built only
// when CERN ROOT is found).
#include <string>

#include "analysis/report.hpp"

namespace qgem::figures {

/// <out>/figures/<name>.pdf and .png, from the tables of the report and the
/// records of the sweeps. Returns the number of figures.
int write_figures(const analysis::Report& report,
                  const analysis::Sweeps& sweeps, const std::string& out);

/// The fits and states of the main sweep as two ROOT trees, "fits" and
/// "states".
void write_root_file(const analysis::Report& report,
                     const analysis::Sweeps& sweeps, const std::string& path);

}  // namespace qgem::figures
