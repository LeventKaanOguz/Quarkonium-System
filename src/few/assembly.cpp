#include "few/assembly.hpp"

#include <algorithm>
#include <complex>
#include <numeric>
#include <stdexcept>

namespace qgem::few::detail {

namespace {

// every permutation of 0..N-1 that maps each group of identical particles onto
// itself
std::vector<std::vector<int>> symmetry_group(
    int N, const std::vector<std::vector<int>>& groups) {
  std::vector<std::vector<int>> out = {[&] {
    std::vector<int> id(N);
    std::iota(id.begin(), id.end(), 0);
    return id;
  }()};
  for (const auto& g : groups) {
    std::vector<int> sorted = g;
    std::sort(sorted.begin(), sorted.end());
    std::vector<std::vector<int>> next;
    std::vector<int> img = sorted;
    do {
      for (const auto& base : out) {
        std::vector<int> p = base;
        for (std::size_t k = 0; k < sorted.size(); ++k) p[sorted[k]] = img[k];
        next.push_back(p);
      }
    } while (std::next_permutation(img.begin(), img.end()));
    out = next;
  }
  return out;
}

Mat real_part_checked(const CMat& m) {
  if (m.imag().cwiseAbs().maxCoeff() > 1e-12)
    throw std::logic_error("few::solve: spin-colour matrix is not real");
  return m.real();
}

}  // namespace

Assembler::Assembler(const FewBodyProblem& problem) : p(problem) {
  N = static_cast<int>(p.m.size());
  if (N < 2 || N > 5) throw std::invalid_argument("few::solve: N = 2..5");
  n = N - 1;
  std::vector<int> id(N);
  std::iota(id.begin(), id.end(), 0);
  ref = make_coordinates(p.m, id);
  inv_mu = SVec(n);
  for (int k = 0; k < n; ++k) inv_mu(k) = 1.0 / ref.mu(k);

  // spin-colour product basis
  const bool has_colour = !p.anti.empty(), has_spin = p.S >= 0;
  if (has_colour) {
    if (static_cast<int>(p.anti.size()) != N)
      throw std::invalid_argument("few::solve: anti has the wrong size");
    col = colour_singlets(p.anti);
  } else {
    col.push_back({CMat::Ones(1, 1), "-"});
  }
  if (has_spin)
    spn = spin_states(N, p.S);
  else
    spn.push_back({CMat::Ones(1, 1), "-"});
  nc = static_cast<int>(col.size());
  nsp = static_cast<int>(spn.size());
  nsc = nc * nsp;

  group = symmetry_group(N, p.identical);
  const auto& G = group;
  invG = 1.0 / static_cast<double>(G.size());

  // pair vectors, and the spin-colour operators per permutation
  w.resize(p.pairs.size());
  for (std::size_t t = 0; t < p.pairs.size(); ++t) {
    const auto& pi = p.pairs[t];
    if (pi.colour && !has_colour)
      throw std::invalid_argument("few::solve: colour factor without colour");
    if (pi.spin && !has_spin)
      throw std::invalid_argument("few::solve: spin factor without spin");
    w[t] = pair_vector(ref, pi.i, pi.j);
  }
  const int dsp = has_spin ? (1 << N) : 1;
  const int dcol = has_colour ? static_cast<int>(std::pow(3, N)) : 1;
  // the pair operators in the product spaces of spin and of colour
  std::vector<CMat> spin_op(p.pairs.size()), colour_op(p.pairs.size());
  for (std::size_t t = 0; t < p.pairs.size(); ++t) {
    const auto& pi = p.pairs[t];
    if (pi.spin) spin_op[t] = sigma_dot(N, pi.i, pi.j);
    if (pi.colour) colour_op[t] = lambda_dot(p.anti, pi.i, pi.j);
  }
  // the projectors on the colour states, averaged over the permutations: in a
  // state of definite symmetry their expectation values are those of the
  // projectors, and the averages commute with every permutation, as the
  // ket-only (anti)symmetrisation requires
  std::vector<CMat> colour_projector;
  if (p.observables && has_colour)
    for (int k = 0; k < nc; ++k) {
      CMat sum = CMat::Zero(dcol, dcol);
      for (const auto& perm : G) {
        const CMat v = permutation_matrix(N, 3, perm) * col[k].v;
        sum += v * v.adjoint();
      }
      colour_projector.push_back(sum * invG);
    }
  for (const auto& perm : G) {
    PermData pd;
    pd.T = permutation_transform(ref, perm);
    const int sign = permutation_sign(perm);
    if (has_spin || has_colour) {
      // product over the groups of the sign each group's permutation carries
      double chi = 1;
      for (std::size_t g = 0; g < p.identical.size(); ++g) {
        const auto& grp = p.identical[g];
        std::vector<int> local;
        for (int x : grp)
          local.push_back(static_cast<int>(
              std::find(grp.begin(), grp.end(), perm[x]) - grp.begin()));
        const int gs = g < p.group_sign.size() ? p.group_sign[g] : -1;
        if (gs < 0) chi *= permutation_sign(local);
      }
      pd.chi = chi;
    } else {
      pd.chi = sign < 0 ? p.spatial_sign : 1;
    }
    const CMat Ps =
        has_spin ? permutation_matrix(N, 2, perm) : CMat::Ones(1, 1);
    const CMat Pc =
        has_colour ? permutation_matrix(N, 3, perm) : CMat::Ones(1, 1);
    // <a_s|X P|b_s> for the spin and colour factors separately
    auto spin_me = [&](const CMat& X) {
      Mat m(nsp, nsp);
      for (int a = 0; a < nsp; ++a)
        for (int b = 0; b < nsp; ++b)
          m(a, b) =
              real_part_checked(spn[a].v.adjoint() * X * Ps * spn[b].v)(0, 0);
      return m;
    };
    auto col_me = [&](const CMat& X) {
      Mat m(nc, nc);
      for (int a = 0; a < nc; ++a)
        for (int b = 0; b < nc; ++b)
          m(a, b) =
              real_part_checked(col[a].v.adjoint() * X * Pc * col[b].v)(0, 0);
      return m;
    };
    auto combine = [&](const Mat& ms, const Mat& mc) {
      Mat r(nsc, nsc);
      for (int sa = 0; sa < nsp; ++sa)
        for (int ca = 0; ca < nc; ++ca)
          for (int sb = 0; sb < nsp; ++sb)
            for (int cb = 0; cb < nc; ++cb)
              r(sa * nc + ca, sb * nc + cb) = ms(sa, sb) * mc(ca, cb);
      return r;
    };
    const Mat s1 = spin_me(CMat::Identity(dsp, dsp)),
              c1 = col_me(CMat::Identity(dcol, dcol));
    pd.O0 = combine(s1, c1);
    for (std::size_t t = 0; t < p.pairs.size(); ++t) {
      const auto& pi = p.pairs[t];
      const Mat ms = pi.spin ? Mat(spin_me(spin_op[t]) * 0.25) : s1;
      const Mat mc = pi.colour ? Mat(col_me(colour_op[t]) * (-3.0 / 16.0)) : c1;
      pd.Ot.push_back(combine(ms, mc));
    }
    for (const CMat& proj : colour_projector)
      pd.Pcol.push_back(combine(s1, col_me(proj)));
    perms.push_back(std::move(pd));
  }
}

void Assembler::block(const SMat& A, double na, const SMat& B, double nb,
                      Mat& H, Mat& S, CMat* Hc) const {
  H.setZero(nsc, nsc);
  S.setZero(nsc, nsc);
  if (Hc) Hc->setZero(nsc, nsc);
  const cplx ekin = std::polar(1.0, -2 * p.csm_theta);
  for (const PermData& pd : perms) {
    const SMat PB = pd.T.transpose() * B * pd.T;
    const PairKernel k = kernel(A, PB, inv_mu);
    const double sP = k.ov * na * nb * pd.chi * invG;
    S += sP * pd.O0;
    H += (sP * (k.kinetic + p.offset)) * pd.O0;
    if (Hc) *Hc += (sP * (ekin * k.kinetic + p.offset)) * pd.O0.cast<cplx>();
    for (std::size_t t = 0; t < p.pairs.size(); ++t) {
      const double c = k.c_of(w[t]);
      double rad = 0;
      cplx radc = 0;
      for (const RadialTerm& rt : p.pairs[t].terms) {
        rad += rt.coef * radial_average(rt, c);
        if (Hc) radc += rt.coef * radial_average_scaled(rt, c, p.csm_theta);
      }
      H += (sP * rad) * pd.Ot[t];
      if (Hc) *Hc += (sP * radc) * pd.Ot[t].cast<cplx>();
    }
  }
}

}  // namespace qgem::few::detail
