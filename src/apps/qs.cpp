// qs: the engine from the command line, through the same request objects as the
// C interface and the bindings.
//   qs run request.json     (or `qs run -` for standard input)
//   qs selection <results> [--rule pm] [--pdg file] [--csv out.csv]
//   qs version
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>

#include "api/engine.hpp"
#include "api/value.hpp"

namespace {

using qgem::api::Value;

// the model-selection rule over the records of a sweep, as a table
int selection(int argc, char** argv) {
  Value req = Value::object();
  req.set("task", "selection");
  req.set("results", argv[2]);
  std::string csv;
  for (int i = 3; i < argc; i += 2) {
    const std::string key = argv[i];
    if (i + 1 >= argc ||
        (key != "--rule" && key != "--pdg" && key != "--csv")) {
      std::cerr << "qs selection: bad option " << key << "\n";
      return 2;
    }
    if (key == "--csv")
      csv = argv[i + 1];
    else
      req.set(key.substr(2), argv[i + 1]);
  }
  const Value answer = Value::parse(qgem::api::run_text(req.dump()));
  if (!answer.at("ok").boolean()) {
    std::cerr << "qs: " << answer.at("error").str() << "\n";
    return 1;
  }
  const Value& r = answer.at("result");
  if (!csv.empty()) {
    std::ofstream f(csv, std::ios::binary);
    f << r.at("csv").str();
    if (!f) {
      std::cerr << "qs: cannot write " << csv << "\n";
      return 1;
    }
  }
  for (const auto& [system, x] : r.at("floors_mev").members())
    std::cout << "declared mass error " << system << ": "
              << x.at("value").number() << " MeV\n";
  for (const auto& row : r.at("rows").items())
    std::cout << row.at("verdict").str() << "  " << row.at("tag").str()
              << "  failed checks " << row.at("n_fail").integer() << "  AIC "
              << row.at("aic").number() << "\n";
  const auto name = [&](const char* key) {
    const Value& v = r.at(key);
    return v.is_null() ? std::string("none") : v.str();
  };
  std::cout << "winner: " << name("winner")
            << "\nbest compromise: " << name("best_compromise") << "\n";
  return 0;
}

}  // namespace

int main(int argc, char** argv) {
  const std::string cmd = argc > 1 ? argv[1] : "";
  if (cmd == "version") {
    std::cout << qgem::api::version() << "\n";
    return 0;
  }
  if (cmd == "selection" && argc >= 3) return selection(argc, argv);
  if (cmd != "run" || argc != 3) {
    std::cerr << "usage: qs run <request.json | ->\n"
                 "       qs selection <results> [--rule pm|apriori|...] "
                 "[--pdg file] [--csv out.csv]\n"
                 "       qs version\n"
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
