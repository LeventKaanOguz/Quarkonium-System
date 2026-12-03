#include "few/quark_model.hpp"

#include <cmath>
#include <numbers>
#include <stdexcept>

#include "models/alpha_s.hpp"

namespace qgem::few {

NRModelOptions nr_options(const std::string& model, const std::string& running,
                          const std::string& spin, double lambda_qcd,
                          double gluon_mass, int nf) {
  if (model != "A" && model != "B")
    throw std::invalid_argument("few::nr_options: models A and B");
  NRModelOptions no;
  no.screened = model == "B";
  if (running == "const") {
    no.running = Running::Constant;
  } else if (running == "gi") {
    no.running = Running::Gaussian;
  } else if (running == "frozen" || running == "apt") {
    no.running = Running::Gaussian;
    const auto shape = running == "frozen"
                           ? make_frozen_coupling(lambda_qcd, gluon_mass, nf)
                           : make_apt_coupling(lambda_qcd, nf);
    const GaussianShape g = fit_gaussian_shape(*shape, default_shape_gamma());
    no.shape_w = g.w;
    no.shape_gamma = g.gamma;
    no.shape_label = running;
  } else {
    throw std::invalid_argument("few::nr_options: running const|gi|frozen|apt");
  }
  no.spin = spin == "none"      ? SpinMode::None
            : spin == "smeared" ? SpinMode::Smeared
                                : SpinMode::FirstOrder;
  return no;
}

double quark_mass(const QuarkModel& qm, char f) {
  const auto it = qm.theta.find(f);
  if (it == qm.theta.end())
    throw std::invalid_argument(std::string("few::quark_mass: no fit for ") +
                                f);
  return it->second(kM1);
}

Vec pair_theta(const QuarkModel& qm, char fi, char fj) {
  if (fi == fj) return qm.theta.at(fi);
  const char lo = quark_mass(qm, fi) < quark_mass(qm, fj) ? fi : fj;
  const char hi = lo == fi ? fj : fi;
  const Vec& a = qm.theta.at(lo);
  const Vec& b = qm.theta.at(hi);
  const double ma = a(kM1), mb = b(kM1);
  const double ra = ma / 2, rb = mb / 2, rab = ma * mb / (ma + mb);
  double t = 0;
  switch (qm.interp_rule) {
    case 0:
    case 2:
      t = (std::log(rab) - std::log(ra)) / (std::log(rb) - std::log(ra));
      break;
    case 1:
      t = (rab - ra) / (rb - ra);
      break;
    default:
      t = (1 / rab - 1 / ra) / (1 / rb - 1 / ra);
  }
  Vec th = a;
  th(kM1) = ma;
  th(kM2) = mb;
  for (int i = kAlphaS; i < th.size(); ++i) {
    if (a(i) == b(i))
      th(i) = a(i);
    else if (qm.interp_rule == 0 && a(i) > 0 && b(i) > 0)
      th(i) = std::exp((1 - t) * std::log(a(i)) + t * std::log(b(i)));
    else
      th(i) = (1 - t) * a(i) + t * b(i);
  }
  return th;
}

std::vector<PairInteraction> quark_pairs(const QuarkModel& qm,
                                         const std::vector<char>& flavour) {
  const NRModelOptions& o = qm.opt;
  if (o.relativistic_kinetic || o.one_loop_nf >= 0)
    throw std::invalid_argument(
        "few::quark_pairs: the N-body code has the non-relativistic kinetic "
        "energy and the tree-level potential only");
  // coupling terms (weights, central ranges) as NRModel::build
  struct Term {
    double w, gamma;
    bool point;
  };
  std::vector<Term> terms;
  if (o.running == Running::Gaussian && !o.shape_w.empty()) {
    for (std::size_t k = 0; k < o.shape_w.size(); ++k)
      if (o.shape_w[k] > 0)
        terms.push_back({o.shape_w[k], o.shape_gamma[k], false});
  } else if (o.running == Running::Gaussian) {
    const auto a = gi_alpha(), g = gi_gamma();
    double tot = 0;
    for (double x : a) tot += x;
    for (std::size_t k = 0; k < a.size(); ++k)
      terms.push_back({a[k] / tot, g[k], false});
  } else {
    terms.push_back({1.0, 0.0, true});
  }

  std::vector<PairInteraction> out;
  const int N = static_cast<int>(flavour.size());
  for (int i = 0; i < N; ++i)
    for (int j = i + 1; j < N; ++j) {
      const Vec th = pair_theta(qm, flavour[i], flavour[j]);
      const double mi = quark_mass(qm, flavour[i]),
                   mj = quark_mass(qm, flavour[j]);
      const double als = th(kAlphaS), b = th(kB), c = th(kC), sg = th(kSigma),
                   mus = th(kMuS);
      const double kappa = 4.0 / 3.0 * als;
      PairInteraction central{
          .i = i, .j = j, .colour = true, .spin = false, .terms = {}};
      for (const Term& t : terms)
        central.terms.push_back(
            t.point ? RadialTerm{RadialKind::Coulomb, -kappa, 0}
                    : RadialTerm{RadialKind::ErfOverR, -kappa * t.w, t.gamma});
      if (!o.screened) {
        central.terms.push_back({RadialKind::Power, b, 1.0});
      } else {
        central.terms.push_back({RadialKind::Const, b / mus, 0});
        central.terms.push_back({RadialKind::Exp, -b / mus, mus});
      }
      if (c != 0) central.terms.push_back({RadialKind::Const, c, 0});
      out.push_back(central);
      if (o.spin != SpinMode::None) {
        PairInteraction contact{
            .i = i, .j = j, .colour = true, .spin = true, .terms = {}};
        for (const Term& t : terms) {
          const double tau =
              t.point ? sg
                      : sg * t.gamma / std::sqrt(t.gamma * t.gamma + sg * sg);
          // (32 alpha_s / (9 sqrt(pi) m_i m_j)) w tau^3 exp(-tau^2 r^2) s_i.s_j
          contact.terms.push_back({RadialKind::Gauss,
                                   32.0 / (9.0 * std::sqrt(std::numbers::pi)) *
                                       t.w * als * tau * tau * tau / (mi * mj),
                                   tau * tau});
        }
        out.push_back(contact);
      }
    }
  return out;
}

const SemayParams& semay_params(const std::string& name) {
  // name, kappa, r_c, p, lambda, Lambda, kappa', A, B, m_{u,d}, m_s, m_c, m_b
  static const SemayParams sets[] = {
      {"AL1", 0.5069, 0.0, 1.0, 0.1653, 0.8321, 1.8609, 1.6553, 0.2204, 0.315,
       0.577, 1.836, 5.227},
      {"AL2", 0.5871, 0.1844, 1.0, 0.1673, 0.8182, 1.8475, 1.6560, 0.2132,
       0.320, 0.587, 1.851, 5.231},
      {"AP1", 0.4242, 0.0, 2.0 / 3.0, 0.3898, 1.1313, 1.8025, 1.5296, 0.3263,
       0.277, 0.553, 1.819, 5.206},
      {"AP2", 0.5743, 0.3466, 2.0 / 3.0, 0.3978, 1.1146, 1.8993, 1.5321, 0.3478,
       0.280, 0.569, 1.840, 5.213},
  };
  for (const auto& s : sets)
    if (s.name == name) return s;
  throw std::invalid_argument("semay_params: AL1|AL2|AP1|AP2, got " + name);
}

double semay_mass(const SemayParams& s, char f) {
  switch (f) {
    case 'u':
    case 'd':
      return s.mq;
    case 's':
      return s.ms;
    case 'c':
      return s.mc;
    case 'b':
      return s.mb;
  }
  throw std::invalid_argument(std::string("semay_mass: unknown flavour ") + f);
}

RadialPair semay_radial(const SemayParams& s, char fi, char fj) {
  const double mi = semay_mass(s, fi), mj = semay_mass(s, fj);
  const double x0 = s.A * std::pow(2 * mi * mj / (mi + mj), -s.B);
  const double beta = 1 / (x0 * x0);
  // coefficient of s_i.s_j = sigma_i.sigma_j / 4
  const double hyp = 4 * 2 * std::numbers::pi * s.kappap / (3 * mi * mj) /
                     (std::pow(std::numbers::pi, 1.5) * x0 * x0 * x0);
  RadialPair out;
  out.central = {{RadialKind::Coulomb, -s.kappa, 0},
                 {RadialKind::Power, s.lambda, s.p},
                 {RadialKind::Const, -s.Lambda, 0}};
  out.spin = {{RadialKind::Gauss, hyp, beta}};
  if (s.rc > 0) {
    // f(r) = 1 - exp(-r/r_c)
    out.central.push_back({RadialKind::Yukawa, s.kappa, 1 / s.rc});
    out.spin.push_back({RadialKind::GaussExp, -hyp, beta, 1 / s.rc});
  }
  return out;
}

std::vector<PairInteraction> semay_pairs(const SemayParams& s,
                                         const std::vector<char>& flavour) {
  std::vector<PairInteraction> out;
  const int N = static_cast<int>(flavour.size());
  for (int i = 0; i < N; ++i)
    for (int j = i + 1; j < N; ++j) {
      RadialPair r = semay_radial(s, flavour[i], flavour[j]);
      out.push_back({.i = i,
                     .j = j,
                     .colour = true,
                     .spin = false,
                     .terms = std::move(r.central)});
      out.push_back({.i = i,
                     .j = j,
                     .colour = true,
                     .spin = true,
                     .terms = std::move(r.spin)});
    }
  return out;
}

double al1_mass(char f) { return semay_mass(semay_params("AL1"), f); }

std::vector<PairInteraction> al1_pairs(const std::vector<char>& flavour) {
  return semay_pairs(semay_params("AL1"), flavour);
}

}  // namespace qgem::few
