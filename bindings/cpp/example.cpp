// C++ links the engine directly (library target qgem) and may use the same
// request objects as every other language.
#include <iostream>

#include "api/engine.hpp"

int main() {
  const auto out = qgem::api::run(qgem::api::Value::parse(
      R"({"task":"spectrum","model":{"family":"AL1"},"particles":["c","c~"],
          "L_max":0,"levels":2})"));
  for (const auto& s : out.at("result").at("states").items())
    std::cout << s.at("state").str() << " n=" << s.at("n").integer() << "  "
              << 1000 * s.at("mass_GeV").number() << " MeV\n";
}
