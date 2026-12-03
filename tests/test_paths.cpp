// The search for the program's own files, in a source tree and when installed.
#include <gtest/gtest.h>
#include <unistd.h>

#include <filesystem>

#include "core/paths.hpp"

namespace fs = std::filesystem;
using qgem::data_root;

TEST(DataRoot, SearchOrder) {
  const fs::path top =
      fs::temp_directory_path() / ("qs-paths-" + std::to_string(::getpid()));
  const fs::path source = top / "source", prefix = top / "prefix",
                 fixed = top / "fixed";
  fs::create_directories(prefix / "share/quarkonium-system/config");
  fs::create_directories(fixed / "config");
  const std::string exe = (prefix / "bin/qs").string();
  const std::string share = (prefix / "share/quarkonium-system").string();

  // an explicit choice wins, whatever it holds
  EXPECT_EQ(data_root("/chosen", source.string(), exe, fixed.string()),
            "/chosen");
  // no source tree: beside the executable
  EXPECT_EQ(data_root("", source.string(), exe, fixed.string()), share);
  // a copy of the executable elsewhere: the configured install directory
  EXPECT_EQ(data_root("", source.string(), (top / "r/.qs-1").string(),
                      fixed.string()),
            fixed.string());
  // the source tree, while it exists, comes before both
  fs::create_directories(source / "config");
  EXPECT_EQ(data_root("", source.string(), exe, fixed.string()),
            source.string());
  fs::remove_all(top);
  EXPECT_EQ(data_root("", source.string(), exe, fixed.string()),
            source.string());
}
