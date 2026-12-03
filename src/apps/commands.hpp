#pragma once
// The commands of `qs` that have their own options. argv[0] is the name of the
// command; the options follow.
#include <string>

namespace qgem::cli {

/// The directory that holds config/ (core/paths.hpp; QS_ROOT overrides).
std::string data_root();

/// qs fit: the end-to-end run (fits, errors, tests, every PDG state).
int fit(int argc, char** argv);
/// qs few: one baryon or tetraquark of Models A/B or a published potential.
int few(int argc, char** argv);
/// qs study: evaluations of a model at given parameters (no fit).
int study(int argc, char** argv);

}  // namespace qgem::cli
