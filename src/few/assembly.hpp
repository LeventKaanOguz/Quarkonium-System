#pragma once
// Internal to the few-body engine: everything of a problem that does not
// depend on its spatial functions (spin-colour states, the (anti)symmetriser,
// the operators of the pairs), and the block of H and S between two of them.
// Shared by solve() and select_functions().
#include <vector>

#include "few/cg.hpp"
#include "few/colourspin.hpp"
#include "few/jacobi.hpp"
#include "few/system.hpp"

namespace qgem::few::detail {

/// One permutation of the symmetry group of the identical particles.
struct PermData {
  SMat T;                 ///< xi(P x) = T xi(x)
  double chi = 1;         ///< sign carried by the permutation
  Mat O0;                 ///< <a|P b> of the spin-colour states
  std::vector<Mat> Ot;    ///< <a|O_t P b>, one per pair interaction
  std::vector<Mat> Pcol;  ///< <a|(Pi_k x 1) P b>, colour projectors
};

class Assembler {
 public:
  /// Throws std::invalid_argument on an inconsistent problem.
  explicit Assembler(const FewBodyProblem& problem);

  const FewBodyProblem& p;
  int N = 0, n = 0;
  Coordinates ref;  ///< K-type, natural order
  SVec inv_mu;
  std::vector<LabelledState> col, spn;  ///< colour and spin states
  int nc = 1, nsp = 1, nsc = 1;         ///< index = spin * nc + colour
  std::vector<std::vector<int>> group;  ///< the symmetry group
  double invG = 1;
  std::vector<SVec> w;  ///< r_ij = w^T xi, one per pair interaction
  std::vector<PermData> perms;

  /// The nsc x nsc blocks <a|H|b> and <a|S|b> of two normalised spatial
  /// functions (norms na, nb); only the ket is (anti)symmetrised. Hc, if not
  /// null, receives the block of the complex-scaled Hamiltonian.
  void block(const SMat& A, double na, const SMat& B, double nb, Mat& H, Mat& S,
             CMat* Hc = nullptr) const;
};

}  // namespace qgem::few::detail
