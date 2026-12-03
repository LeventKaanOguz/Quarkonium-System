// qs: the engine from the command line, through the same request objects as the
// C interface and the bindings.
//   qs run request.json     (or `qs run -` for standard input)
//   qs version
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>

#include "api/engine.hpp"

int main(int argc, char** argv) {
  const std::string cmd = argc > 1 ? argv[1] : "";
  if (cmd == "version") {
    std::cout << qgem::api::version() << "\n";
    return 0;
  }
  if (cmd != "run" || argc != 3) {
    std::cerr << "usage: qs run <request.json | -> | qs version\n"
                 "request objects: docs/API.md\n";
    return 2;
  }
  std::stringstream text;
  if (std::string(argv[2]) == "-") {
    text << std::cin.rdbuf();
  } else {
    std::ifstream f(argv[2]);
    if (!f) {
      std::cerr << "qs: cannot read " << argv[2] << "\n";
      return 2;
    }
    text << f.rdbuf();
  }
  const std::string out = qgem::api::run_text(text.str());
  std::cout << out << "\n";
  return out.rfind("{\"ok\":true", 0) == 0 ? 0 : 1;
}
