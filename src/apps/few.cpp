// qs few: baryons, tetraquarks and pentaquarks of Models A/B from the
// parameters of the meson fits (multiquark notes). Prints one JSON object to
// stdout.
//
//   qs few --model A --running apt --spin smeared
//            --theta c:1.668,1.966,0.117,0,1.540,0.1
//            --particles c,c,c --S 1.5 [--anti 0,0,0]
//            [--basis n,r1,rmax] [--rmax-cluster R] [--random N] [--seed S]
//            [--rule k] [--levels L]
//            [--select N [--select-pool M] [--select-take K]
//             [--select-range r1,rmax] [--select-seed S]]
//   qs few --potential al1|al2|ap1|ap2 --particles b,b,u,d --S 1
//            --isospin0 2,3 ...
//
// --theta f:m,alpha_s,b,c,sigma,mu_s  fitted parameters of the f fbar system
// --particles  flavours in the supported orders: q q qbar qbar (anti 0,0,1,1),
//              q qbar q qbar (anti 0,1,0,1), q q q, q qbar,
//              q q q q qbar (anti 0,0,0,0,1; use a small basis, n = 2 or 3)
// --potential fitted|al1|al2|ap1|ap2  the meson-fit models A/B (default) or a
//              potential of Semay and Silvestre-Brac (flavours u, d, s, c, b)
// --isospin0 i,j  particles i and j (u and d, both quarks or both
//              antiquarks) form an isospin-0 pair: flavour antisymmetric, so
//              their space-spin-colour state is symmetric
// --csm theta  complex scaling (radians): adds "csm_E", the eigenvalues of
//              H(theta) (GeV, [re, im]), restricted by --csm-window lo,hi
// --mass-scale mu_ref  scale the ranges of each coordinate/pair with its
//              reduced mass (r1 by (mu_ref/mu)^1/2, rmax by (mu_ref/mu)^1/3)
// --select N   add N Gaussians chosen by stochastic variational selection for
//              the lowest level: in each round M candidates (default 150) with
//              ranges in the window r1,rmax (default 0.1,6 GeV^-1) are drawn
//              with seed S and the best K (default 5) are kept; the enlarged
//              problem is then solved from scratch. Adds "selection":
//              [[spatial functions, lowest level (GeV)], ...] per round.
#include <iostream>
#include <map>
#include <sstream>
#include <string>
#include <vector>

#include "apps/commands.hpp"
#include "few/quark_model.hpp"
#include "few/select.hpp"
#include "few/standard.hpp"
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

int qgem::cli::few(int argc, char** argv) {
  try {
    std::string model = "A", running = "const", spin = "first";
    double lambda = 0.30, gluon = 0.50, S = 0;
    std::map<char, Vec> theta;
    std::vector<char> flavour;
    std::vector<bool> anti;
    int n = 10, nrand = 0, rule = 0, levels = 4;
    double r1 = 0.05, rmax = 8.0, rclus = -1;
    unsigned long seed = 20261202;
    std::string potential = "fitted";
    double mscale = 0, csm = 0, csm_lo = -1e9, csm_hi = 1e9;
    std::vector<std::pair<int, int>> iso0;
    SelectionSpec sel;
    for (int i = 1; i < argc; ++i) {
      const std::string a = argv[i];
      auto next = [&]() -> std::string {
        if (i + 1 >= argc)
          throw std::invalid_argument("missing value after " + a);
        return argv[++i];
      };
      if (a == "--model")
        model = next();
      else if (a == "--select")
        sel.n_add = std::stoi(next());
      else if (a == "--select-pool")
        sel.pool = std::stoi(next());
      else if (a == "--select-take")
        sel.take = std::stoi(next());
      else if (a == "--select-seed")
        sel.seed = std::stoul(next());
      else if (a == "--select-range") {
        const auto v = split(next(), ',');
        if (v.size() != 2)
          throw std::invalid_argument("--select-range r1,rmax");
        sel.r1 = std::stod(v[0]), sel.rmax = std::stod(v[1]);
      } else if (a == "--running")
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
        for (const auto& f : split(next(), ',')) anti.push_back(f == "1");
      } else if (a == "--basis") {
        const auto b = split(next(), ',');
        if (b.size() != 3) throw std::invalid_argument("--basis n,r1,rmax");
        n = std::stoi(b[0]), r1 = std::stod(b[1]), rmax = std::stod(b[2]);
      } else {
        throw std::invalid_argument("unknown option " + a);
      }
    }
    const bool sem = potential != "fitted";
    std::string sem_name = potential;
    for (auto& ch : sem_name) ch = static_cast<char>(std::toupper(ch));
    if (sem) semay_params(sem_name);  // throws on an unknown name
    QuarkModel qm;
    if (!sem) {
      qm.opt = nr_options(model, running, spin, lambda, gluon);
      qm.theta = theta;
      qm.interp_rule = rule;
    }

    StandardSpec spec{.flavour = flavour,
                      .anti = anti,
                      .m = {},
                      .S = S,
                      .isospin0 = iso0,
                      .n = n,
                      .r1 = r1,
                      .rmax = rmax,
                      .rmax_cluster = rclus,
                      .random = nrand,
                      .seed = seed,
                      .mass_scale = mscale,
                      .csm_theta = csm};
    for (char f : flavour)
      spec.m.push_back(sem ? semay_mass(semay_params(sem_name), f)
                           : quark_mass(qm, f));
    FewBodyProblem p = standard_problem(
        spec, sem ? semay_pairs(semay_params(sem_name), flavour)
                  : quark_pairs(qm, flavour));
    Selection chosen;
    if (sel.n_add != 0) {
      chosen = select_functions(p, sel);
      p.extra.insert(p.extra.end(), chosen.functions.begin(),
                     chosen.functions.end());
    }
    const FewBodyResult r = solve(p, levels);

    constexpr double hbarc = 0.1973269804;  // GeV fm
    std::cout << "{\n  \"particles\": \""
              << std::string(flavour.begin(), flavour.end()) << "\",\n"
              << "  \"potential\": \"" << potential << "\",\n"
              << "  \"anti\": "
              << jarr(p.anti, [](bool b) { return std::string(b ? "1" : "0"); })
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
    if (!chosen.history.empty())
      std::cout << ",\n  \"selection\": "
                << jarr(chosen.history, [](const SelectionRound& h) {
                     return "[" + std::to_string(h.n_spatial) + ", " +
                            jnum(h.E) + "]";
                   });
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
    std::cerr << "qs few: " << e.what() << "\n";
    return 1;
  }
  return 0;
}
