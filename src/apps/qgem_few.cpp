// qgem_few: baryons and tetraquarks of Models A/B from the parameters of the
// meson fits (multiquark notes). Prints one JSON object to stdout.
//
//   qgem_few --model A --running apt --spin smeared \
//            --theta c:1.668,1.966,0.117,0,1.540,0.1 \
//            --particles c,c,c --S 1.5 [--anti 0,0,0] \
//            [--basis n,r1,rmax] [--rmax-cluster R] [--random N] [--seed S]
//            [--rule k] [--levels L]
//   qgem_few --potential al1 --particles b,b,u,d --S 1 --isospin0 2,3 ...
//
// --theta f:m,alpha_s,b,c,sigma,mu_s  fitted parameters of the f fbar system
// --particles  flavours in the supported orders: q q qbar qbar (anti 0,0,1,1),
//              q qbar q qbar (anti 0,1,0,1), q q q, q qbar
// --potential fitted|al1  the meson-fit models A/B (default) or the AL1
//              potential of Semay and Silvestre-Brac (flavours u, d, s, c, b)
// --isospin0 i,j  particles i and j (u and d, both quarks or both
//              antiquarks) form an isospin-0 pair: flavour antisymmetric, so
//              their space-spin-colour state is symmetric
// --csm theta  complex scaling (radians): adds "csm_E", the eigenvalues of
//              H(theta) (GeV, [re, im]), restricted by --csm-window lo,hi
// --mass-scale mu_ref  scale the ranges of each coordinate/pair with its
//              reduced mass (r1 by (mu_ref/mu)^1/2, rmax by (mu_ref/mu)^1/3)
#include <iostream>
#include <map>
#include <sstream>
#include <string>
#include <vector>

#include "few/quark_model.hpp"
#include "few/system.hpp"

using namespace qgem;
using namespace qgem::few;

namespace {

std::vector<std::string> split(const std::string& s, char sep) {
  std::vector<std::string> out;
  std::stringstream ss(s);
  std::string item;
  while (std::getline(ss, item, sep)) out.push_back(item);
  return out;
}

std::string jnum(double x) {
  std::ostringstream o;
  o.precision(12);
  o << x;
  return o.str();
}

template <class T, class F>
std::string jarr(const std::vector<T>& v, F&& f) {
  std::string s = "[";
  for (std::size_t i = 0; i < v.size(); ++i) s += (i ? ", " : "") + f(v[i]);
  return s + "]";
}

}  // namespace

int main(int argc, char** argv) {
  try {
    std::string model = "A", running = "const", spin = "first";
    double lambda = 0.30, gluon = 0.50, S = 0;
    std::map<char, Vec> theta;
    std::vector<char> flavour;
    std::vector<bool> anti;
    bool anti_given = false;
    int n = 10, nrand = 0, rule = 0, levels = 4;
    double r1 = 0.05, rmax = 8.0, rclus = -1;
    unsigned long seed = 20261202;
    std::string potential = "fitted";
    double mscale = 0, csm = 0, csm_lo = -1e9, csm_hi = 1e9;
    std::vector<std::pair<int, int>> iso0;
    for (int i = 1; i < argc; ++i) {
      const std::string a = argv[i];
      auto next = [&]() -> std::string {
        if (i + 1 >= argc)
          throw std::invalid_argument("missing value after " + a);
        return argv[++i];
      };
      if (a == "--model")
        model = next();
      else if (a == "--running")
        running = next();
      else if (a == "--spin")
        spin = next();
      else if (a == "--lambda")
        lambda = std::stod(next());
      else if (a == "--gluon-mass")
        gluon = std::stod(next());
      else if (a == "--S")
        S = std::stod(next());
      else if (a == "--rule")
        rule = std::stoi(next());
      else if (a == "--levels")
        levels = std::stoi(next());
      else if (a == "--random")
        nrand = std::stoi(next());
      else if (a == "--seed")
        seed = std::stoul(next());
      else if (a == "--rmax-cluster")
        rclus = std::stod(next());
      else if (a == "--potential")
        potential = next();
      else if (a == "--mass-scale")
        mscale = std::stod(next());
      else if (a == "--csm")
        csm = std::stod(next());
      else if (a == "--csm-window") {
        const auto v = split(next(), ',');
        if (v.size() != 2) throw std::invalid_argument("--csm-window lo,hi");
        csm_lo = std::stod(v[0]), csm_hi = std::stod(v[1]);
      } else if (a == "--isospin0") {
        const auto v = split(next(), ',');
        if (v.size() != 2) throw std::invalid_argument("--isospin0 i,j");
        iso0.emplace_back(std::stoi(v[0]), std::stoi(v[1]));
      } else if (a == "--theta") {
        const std::string v = next();
        const auto parts = split(v.substr(2), ',');
        if (v.size() < 3 || v[1] != ':' || parts.size() != 6)
          throw std::invalid_argument("--theta f:m,alpha_s,b,c,sigma,mu_s");
        Vec th(7);
        th << std::stod(parts[0]), std::stod(parts[0]), std::stod(parts[1]),
            std::stod(parts[2]), std::stod(parts[3]), std::stod(parts[4]),
            std::stod(parts[5]);
        theta[v[0]] = th;
      } else if (a == "--particles") {
        for (const auto& f : split(next(), ',')) flavour.push_back(f.at(0));
      } else if (a == "--anti") {
        anti_given = true;
        for (const auto& f : split(next(), ',')) anti.push_back(f == "1");
      } else if (a == "--basis") {
        const auto b = split(next(), ',');
        if (b.size() != 3) throw std::invalid_argument("--basis n,r1,rmax");
        n = std::stoi(b[0]), r1 = std::stod(b[1]), rmax = std::stod(b[2]);
      } else {
        throw std::invalid_argument("unknown option " + a);
      }
    }
    const int N = static_cast<int>(flavour.size());
    if (N < 2 || N > 4) throw std::invalid_argument("--particles: 2 to 4");
    if (!anti_given) {
      anti.assign(N, false);
      if (N == 2) anti = {false, true};
      if (N == 4) anti = {false, false, true, true};
    }
    const bool al1 = potential == "al1";
    if (!al1 && potential != "fitted")
      throw std::invalid_argument("--potential fitted|al1");
    QuarkModel qm;
    if (!al1) {
      qm.opt = nr_options(model, running, spin, lambda, gluon);
      qm.theta = theta;
      qm.interp_rule = rule;
    }

    FewBodyProblem p;
    for (char f : flavour) p.m.push_back(al1 ? al1_mass(f) : quark_mass(qm, f));
    p.anti = anti;
    p.S = S;
    p.pairs = al1 ? al1_pairs(flavour) : quark_pairs(qm, flavour);
    double off = 0;
    for (double m : p.m) off += m;
    p.offset = off;
    // isospin-0 pairs: a symmetric group (u and d count as one flavour there)
    std::vector<bool> used(N, false);
    for (auto [i, j] : iso0) {
      if (i < 0 || j < 0 || i >= N || j >= N || anti[i] != anti[j] ||
          std::string("ud").find(flavour[i]) == std::string::npos ||
          std::string("ud").find(flavour[j]) == std::string::npos ||
          p.m[i] != p.m[j])
        throw std::invalid_argument(
            "--isospin0: two u/d quarks or antiquarks of equal mass");
      p.identical.push_back({i, j});
      p.group_sign.push_back(+1);
      used[i] = used[j] = true;
    }
    // identical particles: same flavour and same quark/antiquark type
    for (int i = 0; i < N; ++i) {
      if (used[i]) continue;
      std::vector<int> g = {i};
      for (int j = i + 1; j < N; ++j)
        if (!used[j] && flavour[j] == flavour[i] && anti[j] == anti[i])
          g.push_back(j), used[j] = true;
      if (g.size() > 1) {
        p.identical.push_back(g);
        p.group_sign.push_back(-1);
      }
    }
    // channels: every K-type rotation (N = 2, 3), the three H-type pairings (N
    // = 4)
    const double rc = rclus > 0 ? rclus : rmax;
    if (N == 2) {
      p.channels = {{{0, 1}, Topology::K, {n}, {r1}, {rmax}}};
    } else if (N == 3) {
      for (auto ord : {std::vector<int>{0, 1, 2}, {1, 2, 0}, {2, 0, 1}})
        p.channels.push_back(
            {ord, Topology::K, {n, n}, {r1, r1}, {rmax, rmax}});
    } else {
      for (auto ord :
           {std::vector<int>{0, 1, 2, 3}, {0, 2, 1, 3}, {0, 3, 1, 2}})
        p.channels.push_back(
            {ord, Topology::H, {n, n, n}, {r1, r1, r1}, {rmax, rmax, rc}});
    }
    p.random = {nrand, r1, rc, seed};
    p.mass_scale_ref = mscale;
    p.csm_theta = csm;
    p.eta = 1e-11;
    const FewBodyResult r = solve(p, levels);

    constexpr double hbarc = 0.1973269804;  // GeV fm
    std::cout << "{\n  \"particles\": \""
              << std::string(flavour.begin(), flavour.end()) << "\",\n"
              << "  \"potential\": \"" << potential << "\",\n"
              << "  \"anti\": "
              << jarr(anti, [](bool b) { return std::string(b ? "1" : "0"); })
              << ",\n  \"S\": " << jnum(S) << ",\n  \"dim\": " << r.dim
              << ", \"kept\": " << r.n_kept
              << ", \"n_spatial\": " << r.n_spatial << ",\n"
              << "  \"colour_labels\": "
              << jarr(r.colour_labels,
                      [](const std::string& s) { return "\"" + s + "\""; })
              << ",\n  \"rms_pairs\": "
              << jarr(r.rms_pairs,
                      [](const std::pair<int, int>& q) {
                        return "[" + std::to_string(q.first) + ", " +
                               std::to_string(q.second) + "]";
                      })
              << ",\n  \"levels\": [\n";
    for (std::size_t l = 0; l < r.levels.size(); ++l) {
      const auto& lv = r.levels[l];
      std::vector<double> rf;
      for (double x : lv.rms) rf.push_back(x * hbarc);
      std::cout << "    {\"M_GeV\": " << jnum(lv.E)
                << ", \"colour_weight\": " << jarr(lv.colour_weight, jnum)
                << ", \"rms_fm\": " << jarr(rf, jnum) << "}"
                << (l + 1 < r.levels.size() ? "," : "") << "\n";
    }
    std::cout << "  ]";
    if (csm > 0) {
      std::cout << ",\n  \"csm_theta\": " << jnum(csm) << ",\n  \"csm_E\": [";
      bool first = true;
      for (const auto& E : r.csm_E)
        if (E.real() >= csm_lo && E.real() <= csm_hi) {
          std::cout << (first ? "" : ", ") << "[" << jnum(E.real()) << ", "
                    << jnum(E.imag()) << "]";
          first = false;
        }
      std::cout << "]";
    }
    std::cout << "\n}\n";
  } catch (const std::exception& e) {
    std::cerr << "qgem_few: " << e.what() << "\n";
    return 1;
  }
  return 0;
}
