#pragma once
// Validity checks of the fits against references they never saw: the spin
// structure against the PDG, m_b - m_c against heavy-quark symmetry, the string
// tension against the lattice, the S-D mixing angle of psi(3770), and the wave
// functions rebuilt from their logged parameters alone.
#include <string>
#include <utility>
#include <vector>

#include "analysis/tables.hpp"
#include "data/pdg.hpp"

namespace qgem::analysis {

/// 1S and 2S hyperfine splittings, the 1P fine-structure ratio and the 1P
/// centre of gravity minus h, model and PDG.
Rows spin_structure_rows(const Records& main, const Tags& tags);
/// |R(0)|^2 of eta_c(1S) over J/psi(1S) from the model's LO widths, against
/// what the PDG widths require with the same QCD factors.
Rows origin_ratio_rows(const Records& main, const Tags& tags,
                       const PdgDatabase& pdg);
Rows quark_mass_rows(const Records& main, const Records& joint,
                     const Tags& tags, const PdgDatabase& pdg);
Rows string_tension_rows(const Records& main, const Records& joint,
                         const Tags& tags);
/// Norm and radial nodes of every logged wave function, rebuilt from the JSON.
Rows wavefunction_check(const api::Value& run);

/// R(r) = sum_n c_n N_n r^L exp(-nu_n r^2) of one logged component.
double radial_value(const std::vector<double>& nu,
                    const std::vector<double>& norm,
                    const std::vector<double>& c, int L, double r);

struct Mixing {
  /// The angles (degrees) and their errors that reproduce the PDG ratio
  /// Gee(psi(3770)) / Gee(psi(2S)) with the model's unmixed wave functions.
  std::vector<std::pair<double, double>> angles;
  double own = 0;  ///< degrees: from the model's own tensor mixing
};
Mixing mixing_angle(const api::Value& run);

/// The lines of the audit (failures are kept).
std::vector<std::string> validity_summary(const Rows& spin, const Rows& masses,
                                          const Rows& tension,
                                          const Rows& waves,
                                          const Mixing& mixing,
                                          const Rows& origin);

}  // namespace qgem::analysis
