#pragma once
// Baryons and all-heavy tetraquarks of the A/B models of the physical set from
// the parameters of their meson fits (no new parameter), and the systems with
// light quarks in the AL1 potential. The solver runs are `qs few` processes;
// a run whose result is stored is not repeated.
//
// multiquark: for every A/B configuration of the physical set
//   baryons     ccc, bbb (S = 3/2), ccb, bbc (1/2, 3/2); mixed flavours with
//               the interpolation rules 0 (central) and 1-3 (systematic)
//   tetraquarks cc cbar cbar, bb bbar bbar (S = 0, 1, 2)
//   thresholds  the model's own L = 0 mesons from the same engine
// and for the representative model every system with a larger basis and the
// S = 0 tetraquarks with a stretched meson-meson coordinate (stabilisation).
#include <functional>
#include <string>
#include <utility>
#include <vector>

#include "analysis/tables.hpp"
#include "api/value.hpp"

namespace qgem::analysis {

struct FewOptions {
  std::string results = "results";
  std::string out = "docs/report";
  std::string qs;    ///< the qs binary (its command `few` solves)
  std::string only;  ///< regular expression on the configuration tag
  int jobs = 2;
};

/// One solver run: its key and the options of `qs few`.
struct FewJob {
  std::string key;
  std::vector<std::string> args;
};

inline const char* const kMultiquarkReference = "A-apt-coff-smeared";

std::vector<FewJob> multiquark_jobs(const std::string& tag,
                                    const api::Value& run);
std::vector<FewJob> stabilisation_jobs(const api::Value& run);
std::vector<FewJob> al1_jobs();

/// The rows of the baryon and tetraquark tables from the stored runs, each
/// {"tag", "label", "results": {key: answer}}.
std::pair<Rows, Rows> multiquark_rows(const std::vector<api::Value>& runs);
Rows stabilisation_rows(const api::Value& stabilisation,
                        const Rows& tetraquarks);
std::string multiquark_markdown(const Rows& baryons, const Rows& tetraquarks,
                                const Rows& stabilisation);
/// The four-body table of AL1 from {key: answer}, and its text.
Rows al1_rows(const api::Value& results);
std::string al1_markdown(const api::Value& results, const Rows& four_body);

/// <out>/tex/mq_*.tex, the tables of the multiquark notes, from the CSV files
/// in <out>/data (those whose source is there). Returns the files written.
std::vector<std::string> write_notes_tex(const std::string& out);

/// Runs what is missing under <results>/multiquark, then writes the CSV files,
/// <out>/multiquark.md and the tables of the notes.
void run_multiquark(const FewOptions& options);
/// The same for AL1: <results>/al1/al1.json, <out>/al1.md.
void run_al1(const FewOptions& options);

}  // namespace qgem::analysis
