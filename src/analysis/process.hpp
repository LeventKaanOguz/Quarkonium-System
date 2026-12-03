#pragma once
// Running the fit binaries as separate processes.
#include <string>
#include <vector>

namespace qgem::analysis {

/// Runs `binary` with `args`, collecting stdout and stderr in the two files;
/// returns the exit status (negative: killed by a signal).
int execute(const std::string& binary, const std::vector<std::string>& args,
            const std::string& out_path, const std::string& err_path);

/// The whole file as text; empty if it cannot be read.
std::string slurp(const std::string& path);

}  // namespace qgem::analysis
