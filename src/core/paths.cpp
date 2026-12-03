#include "core/paths.hpp"

#include <filesystem>

namespace qgem {

std::string data_root(const std::string& from_env,
                      const std::string& source_dir, const std::string& exe,
                      const std::string& install_dir) {
  namespace fs = std::filesystem;
  if (!from_env.empty()) return from_env;
  const auto holds_config = [](const fs::path& p) {
    std::error_code ec;
    return !p.empty() && fs::is_directory(p / "config", ec);
  };
  if (holds_config(source_dir)) return source_dir;
  if (!exe.empty()) {
    const fs::path share =
        fs::path(exe).parent_path().parent_path() / "share/quarkonium-system";
    if (holds_config(share)) return share.string();
  }
  if (holds_config(install_dir)) return install_dir;
  return source_dir;
}

}  // namespace qgem
