#pragma once
// Where the files that belong to the program (config/) are found, in a source
// tree and after `cmake --install`.
#include <string>

namespace qgem {

/// The first of: `from_env` if not empty; `source_dir`; the share directory
/// beside the executable (<exe>/../../share/quarkonium-system); `install_dir`.
/// All but the first must contain a config/ directory; if none does,
/// `source_dir` is returned and opening a file reports what is missing.
std::string data_root(const std::string& from_env,
                      const std::string& source_dir, const std::string& exe,
                      const std::string& install_dir);

}  // namespace qgem
