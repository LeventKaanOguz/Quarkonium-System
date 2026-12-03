#include "root/figures.hpp"

#include <TBox.h>
#include <TCanvas.h>
#include <TColor.h>
#include <TError.h>
#include <TF1.h>
#include <TFile.h>
#include <TGraph.h>
#include <TGraphAsymmErrors.h>
#include <TGraphErrors.h>
#include <TH1F.h>
#include <TH2F.h>
#include <THStack.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TPad.h>
#include <TROOT.h>
#include <TStyle.h>
#include <TTree.h>

#include <algorithm>
#include <array>
#include <cctype>
#include <cmath>
#include <filesystem>
#include <functional>
#include <limits>
#include <map>
#include <memory>
#include <numbers>
#include <set>
#include <stdexcept>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

#include "analysis/markdown.hpp"
#include "analysis/tables.hpp"
#include "analysis/validity.hpp"

namespace qgem::figures {

namespace fs = std::filesystem;
using analysis::cell_number;
using analysis::need_run;
using analysis::need_system;
using analysis::num;
using analysis::number_or_nan;
using analysis::numbers_of;
using analysis::Records;
using analysis::Rows;
using analysis::system_of;
using analysis::Tags;
using analysis::truthy;
using api::Value;

namespace {

constexpr double kNaN = std::numeric_limits<double>::quiet_NaN();
constexpr double kPi = std::numbers::pi;

// categorical slots in fixed order (validated palette, light mode)
struct Palette {
  std::array<int, 8> col{};
  int ink = 0, ink2 = 0, grid = 0, band = 0;
};
Palette colour;

void style() {
  gROOT->SetBatch(true);
  gErrorIgnoreLevel = kWarning;
  TH1::AddDirectory(false);
  const std::array<const char*, 8> hex{"#2a78d6", "#eb6834", "#1baf7a",
                                       "#eda100", "#e87ba4", "#008300",
                                       "#6250d6", "#e34948"};
  for (std::size_t i = 0; i < hex.size(); ++i)
    colour.col[i] = TColor::GetColor(hex[i]);
  colour.ink = TColor::GetColor("#0b0b0b");
  colour.ink2 = TColor::GetColor("#52514e");
  colour.grid = TColor::GetColor("#e4e3df");
  colour.band = TColor::GetColor("#dcdad3");
  TStyle* s = gStyle;
  s->SetOptStat(0);
  s->SetOptTitle(0);
  s->SetTextFont(42);
  for (const char* ax : {"x", "y", "z"}) {
    s->SetLabelFont(42, ax);
    s->SetTitleFont(42, ax);
    s->SetLabelSize(0.035, ax);
    s->SetTitleSize(0.040, ax);
    s->SetLabelColor(colour.ink2, ax);
    s->SetTitleColor(colour.ink, ax);
    s->SetAxisColor(colour.ink2, ax);
  }
  s->SetLegendFont(42);
  s->SetLegendBorderSize(0);
  s->SetLegendFillColor(0);
  s->SetLegendTextSize(0.035);
  const auto transparent = [](auto* st) {  // grid lines stay visible
    if constexpr (requires { st->SetLegendFillStyle(0); })
      st->SetLegendFillStyle(0);
  };
  transparent(s);
  s->SetFrameLineColor(colour.ink2);
  s->SetGridColor(colour.grid);
  s->SetGridStyle(1);
  s->SetPadTickX(0);
  s->SetPadTickY(0);
  s->SetEndErrorSize(0);
  s->SetCanvasColor(0);
  s->SetPadColor(0);
  s->SetFrameFillColor(0);
}

// A canvas and the objects drawn on it, saved as PDF and PNG.
class Figure {
 public:
  Figure(const std::string& dir, const std::string& name, int width, int height)
      : dir_(dir),
        name_(name),
        canvas_(std::make_unique<TCanvas>(name.c_str(), "", width, height)) {}
  TCanvas& canvas() { return *canvas_; }
  template <class T, class... A>
  T* make(A&&... args) {
    auto* object = new T(std::forward<A>(args)...);
    owned_.emplace_back(object);
    return object;
  }
  TLatex* text(double x, double y, const std::string& s, double size = 0.035,
               int color = -1, int align = 11, bool ndc = true) {
    TLatex* t = make<TLatex>(x, y, s.c_str());
    if (ndc) t->SetNDC();
    t->SetTextSize(size);
    t->SetTextColor(color < 0 ? colour.ink : color);
    t->SetTextAlign(align);
    t->SetTextFont(42);
    t->Draw();
    return t;
  }
  TLine* line(double x1, double y1, double x2, double y2, int color,
              int style = 1) {
    TLine* l = make<TLine>(x1, y1, x2, y2);
    l->SetLineColor(color);
    l->SetLineStyle(style);
    l->Draw();
    return l;
  }
  TH1F* frame1(const std::string& name, int n, double lo, double hi) {
    return make<TH1F>(name.c_str(), "", n, lo, hi);
  }
  TH2F* frame2(const std::string& name, int nx, double x0, double x1, int ny,
               double y0, double y1) {
    return make<TH2F>(name.c_str(), "", nx, x0, x1, ny, y0, y1);
  }
  TLegend* legend(double x1, double y1, double x2, double y2) {
    return make<TLegend>(x1, y1, x2, y2);
  }
  void save() {
    for (const char* ext : {".pdf", ".png"})
      canvas_->SaveAs((dir_ + "/" + name_ + ext).c_str());
    canvas_.reset();  // before the objects drawn on it
  }

 private:
  std::string dir_, name_;
  std::vector<std::unique_ptr<TObject>> owned_;
  std::unique_ptr<TCanvas> canvas_;
};

std::string describe(const std::string& tag) {
  std::string s = analysis::label_of(tag);
  const auto at = s.find("fit mu_s");
  if (at != std::string::npos) s.replace(at, 8, "fit #mu_{s}");
  return s;
}

// PDG name -> ROOT TLatex: eta_c(1S) -> #eta_{c}(1S)
std::string tlabel(const std::string& name) {
  if (name.starts_with("J/psi")) {
    std::string s = name;
    s.replace(2, 3, "#psi");
    return s;
  }
  std::size_t i = 0;
  while (i < name.size() && std::isalpha(static_cast<unsigned char>(name[i])))
    ++i;
  if (i == 0) return name;
  std::string base = name.substr(0, i), sub;
  if (i < name.size() && name[i] == '_') {
    std::size_t j = i + 1;
    while (j < name.size() && std::isalnum(static_cast<unsigned char>(name[j])))
      ++j;
    if (j > i + 1) {
      sub = name.substr(i + 1, j - i - 1);
      i = j;
    }
  }
  for (const char* greek : {"eta", "chi", "psi", "Upsilon"})
    if (base == greek) base = "#" + base;
  return base + (sub.empty() ? "" : "_{" + sub + "}") + name.substr(i);
}

double d(const Value& v, const std::string& key) {
  return number_or_nan(v, key);
}
double or_zero(const Value& v, const std::string& key) {
  const double x = d(v, key);
  return std::isnan(x) ? 0.0 : x;
}
std::string flavour(const std::string& system) {
  return system == "ccbar" ? "c#bar{c}" : "b#bar{b}";
}
const std::array<std::string, 2> kBoth{"ccbar", "bbar"};

void pixel_axes(TH2F* h, int ylabel, int xlabel, int xtitle, double offset) {
  h->GetYaxis()->SetLabelFont(43);
  h->GetYaxis()->SetLabelSize(ylabel);
  h->GetYaxis()->SetTickLength(0);
  h->GetXaxis()->SetLabelFont(43);
  h->GetXaxis()->SetLabelSize(xlabel);
  h->GetXaxis()->SetTitleFont(43);
  h->GetXaxis()->SetTitleSize(xtitle);
  h->GetXaxis()->SetTitleOffset(offset);
}
void plain_log(TAxis* a) {
  a->SetMoreLogLabels();
  a->SetNoExponent();
}
void marks(TGraph* g, int style, int color, double size) {
  g->SetMarkerStyle(style);
  g->SetMarkerColor(color);
  g->SetLineColor(color);
  g->SetMarkerSize(size);
}

// dot plot: the theory floor of each configuration with its 68 % interval
void ranking(const std::string& dir, const Rows& rows) {
  const int n = static_cast<int>(rows.size()), H = 160 + 22 * n;
  Figure f(dir, "ranking_floor", 1100, H);
  TCanvas& c = f.canvas();
  c.SetLeftMargin(0.30);
  c.SetRightMargin(0.04);
  c.SetTopMargin(60.0 / H);
  c.SetBottomMargin(100.0 / H);
  c.SetLogx();
  c.SetGridx();
  double xmax = 0;
  for (const auto& r : rows)
    xmax = std::max(
        {xmax, cell_number(r, "ccbar_floor"), cell_number(r, "bbar_floor")});
  xmax *= 1.6;
  TH2F* h = f.frame2("hr", 10, 1.0, xmax, n, 0, n);
  h->GetXaxis()->SetTitle("theory floor #sigma_{th} (MeV)  #leftarrow better");
  plain_log(h->GetXaxis());
  for (int k = 0; k < n; ++k) {
    const std::string label =
        describe(rows[k].str("tag", "")) +
        (truthy(rows[k], "degenerate") ? "  (degenerate)" : "");
    h->GetYaxis()->SetBinLabel(n - k, label.c_str());
  }
  // pixel-sized fonts: the canvas height grows with n
  pixel_axes(h, 15, 20, 22, 1.6);
  h->Draw();
  std::array<TGraphAsymmErrors*, 2> graphs{};
  for (int j = 0; j < 2; ++j) {
    TGraphAsymmErrors* g = graphs[j] = f.make<TGraphAsymmErrors>();
    for (int k = 0; k < n; ++k) {
      const std::string s = kBoth[j];
      const double x = std::max(cell_number(rows[k], s + "_floor"), 1.01);
      g->SetPoint(k, x, n - k - 0.5 + (j ? 0.12 : -0.12));
      const double lo = cell_number(rows[k], s + "_floor_lo");
      const double hi = cell_number(rows[k], s + "_floor_hi");
      if (std::isfinite(lo) && std::isfinite(hi))
        g->SetPointError(k, std::max(x - std::max(lo, 1.0), 0.0),
                         std::max(hi - x, 0.0), 0, 0);
    }
    marks(g, j == 0 ? 20 : 21, colour.col[j], 1.1);
    g->Draw("PZ same");
  }
  TLegend* leg = f.legend(0.72, 1 - 55.0 / H, 0.96, 1 - 8.0 / H);
  leg->SetTextFont(43);
  leg->SetTextSize(20);
  leg->SetNColumns(2);
  leg->AddEntry(graphs[0], "c#bar{c}", "p");
  leg->AddEntry(graphs[1], "b#bar{b}", "p");
  leg->Draw();
  f.save();
}

// model - PDG for every state, a few models side by side
void residuals(const std::string& dir, const Records& runs, const Tags& tags,
               const std::string& system, const std::string& name) {
  const Value& first = need_system(need_run(runs, tags.at(0)), system);
  const auto& states = first.at("states").items();
  const int n = static_cast<int>(states.size());
  Figure f(dir, name, 1200, 650);
  TCanvas& c = f.canvas();
  c.SetBottomMargin(0.24);
  c.SetLeftMargin(0.09);
  c.SetRightMargin(0.02);
  c.SetTopMargin(0.12);
  c.SetGridy();
  const double lo = -130, hi = 150;
  TH1F* h = f.frame1("h" + name, n, 0, n);
  int fitted = 0;
  for (int k = 0; k < n; ++k) {
    h->GetXaxis()->SetBinLabel(k + 1,
                               tlabel(states[k].str("label", "")).c_str());
    fitted += truthy(states[k], "in_fit");
  }
  h->GetXaxis()->LabelsOption("v");
  h->GetXaxis()->SetLabelSize(0.040);
  h->SetMinimum(lo);
  h->SetMaximum(hi);
  h->GetYaxis()->SetTitle("M_{model} #minus M_{PDG} (MeV)");
  h->Draw("AXIS");
  TBox* box = f.make<TBox>(fitted, lo, n, hi);
  box->SetFillColorAlpha(colour.band, 0.35);
  box->Draw();
  f.text(fitted + 0.1, hi - 12, "above threshold: predictions", 0.032,
         colour.ink2, 11, false);
  f.text(0.1, hi - 12, "fitted", 0.032, colour.ink2, 11, false);
  f.line(0, 0, n, 0, colour.ink2);
  TLegend* leg = f.legend(0.09, 0.89, 0.98, 0.99);
  const int m = static_cast<int>(tags.size());
  leg->SetNColumns(m);
  for (int j = 0; j < m; ++j) {
    const Value& s = need_system(need_run(runs, tags[j]), system);
    const double floor = d(s, "sigma_th_GeV");
    TGraphErrors* g = f.make<TGraphErrors>();
    int k = 0;
    for (const auto& x : s.at("states").items()) {
      const double shift = (j - (m - 1) / 2.0) * 0.14;
      const double v = 1e3 * (d(x, "model_GeV") - d(x, "pdg_GeV"));
      g->SetPoint(k, k + 0.5 + shift, std::max(lo + 2, std::min(hi - 2, v)));
      g->SetPointError(k, 0,
                       1e3 * std::hypot(or_zero(x, "sigma_par_GeV"), floor));
      ++k;
    }
    marks(g, 20, colour.col[j % 8], 1.0);
    g->SetLineWidth(2);
    g->Draw("PZ same");
    leg->AddEntry(g,
                  (describe(tags[j]) +
                   " (#sigma_{th} = " + num("%.1f", 1e3 * floor) + ")")
                      .c_str(),
                  "p");
  }
  leg->Draw();
  h->Draw("AXIS same");
  f.save();
}

// level diagram by J^PC column: PDG and model
void spectrum(const std::string& dir, const Value& run,
              const std::string& system, const std::string& name,
              const std::string& title) {
  const Value& s = need_system(run, system);
  const std::array<std::pair<const char*, const char*>, 8> columns{
      {{"1S0", "0^{#minus+}"},
       {"3S1", "1^{#minus#minus}"},
       {"1P1", "1^{+#minus}"},
       {"3P0", "0^{++}"},
       {"3P1", "1^{++}"},
       {"3P2", "2^{++}"},
       {"3D1", "1^{#minus#minus} (D)"},
       {"3D2", "2^{#minus#minus}"}}};
  std::vector<std::pair<std::string, std::string>> used;
  const auto& states = s.at("states").items();
  for (const auto& [channel, jpc] : columns)
    if (std::any_of(states.begin(), states.end(), [&](const Value& x) {
          return x.str("channel", "") == channel;
        }))
      used.emplace_back(channel, jpc);
  double lo = std::numeric_limits<double>::infinity(), hi = -lo;
  for (const auto& x : states)
    for (const char* key : {"pdg_GeV", "model_GeV"}) {
      const double v = d(x, key);
      if (!std::isfinite(v)) continue;
      lo = std::min(lo, v);
      hi = std::max(hi, v);
    }
  lo -= 0.08;
  hi += 0.08;
  Figure f(dir, name, 1000, 700);
  TCanvas& c = f.canvas();
  c.SetLeftMargin(0.10);
  c.SetRightMargin(0.03);
  c.SetTopMargin(0.08);
  const int n = static_cast<int>(used.size());
  TH1F* h = f.frame1("h" + name, n, 0, n);
  for (int k = 0; k < n; ++k)
    h->GetXaxis()->SetBinLabel(k + 1, used[k].second.c_str());
  h->GetXaxis()->SetLabelSize(0.045);
  h->SetMinimum(lo);
  h->SetMaximum(hi);
  h->GetYaxis()->SetTitle("mass (GeV)");
  h->Draw("AXIS");
  const double threshold = system == "ccbar" ? 3.7297 : 10.5590;
  f.line(0, threshold, n, threshold, colour.ink2, 2);
  f.text(0.05, threshold + 0.01,
         system == "ccbar" ? "D#bar{D} threshold" : "B#bar{B} threshold", 0.030,
         colour.ink2, 11, false);
  const double floor = or_zero(s, "sigma_th_GeV");
  for (const auto& x : states) {
    const auto it = std::find_if(used.begin(), used.end(), [&](const auto& u) {
      return u.first == x.str("channel", "");
    });
    if (it == used.end()) continue;
    const double k = static_cast<double>(it - used.begin());
    const double e = or_zero(x, "sigma_exp_GeV"), pdg = d(x, "pdg_GeV");
    if (e > 0.0005) {
      TBox* band = f.make<TBox>(k + 0.12, pdg - e, k + 0.48, pdg + e);
      band->SetFillColorAlpha(colour.ink2, 0.35);
      band->Draw();
    }
    f.line(k + 0.12, pdg, k + 0.48, pdg, colour.ink)->SetLineWidth(3);
    const double m = d(x, "model_GeV");
    if (!std::isfinite(m)) continue;
    const double w = x.number("floor_w", 1.0);
    const double par = or_zero(x, "sigma_par_GeV");
    const double numerical = or_zero(x, "sigma_num_GeV");
    const double err = std::max(
        std::sqrt(floor * w * floor * w + par * par + numerical * numerical),
        0.0015);
    const int col = colour.col[truthy(x, "in_fit") ? 0 : 1];
    TBox* model = f.make<TBox>(k + 0.52, m - err, k + 0.88, m + err);
    model->SetFillColorAlpha(col, 0.45);
    model->Draw();
    f.line(k + 0.52, m, k + 0.88, m, col)->SetLineWidth(2);
  }
  TLegend* leg = f.legend(0.36, 0.80, 0.97, 0.92);
  TLine* l = f.make<TLine>();
  l->SetLineWidth(3);
  l->SetLineColor(colour.ink);
  std::array<TBox*, 2> boxes{};
  for (int j = 0; j < 2; ++j) {
    boxes[j] = f.make<TBox>();
    boxes[j]->SetFillColor(colour.col[j]);
  }
  leg->AddEntry(l, "PDG (band: #pm#sigma_{exp})", "l");
  leg->AddEntry(boxes[0],
                "model, fitted (box: "
                "#pm#sqrt{#sigma_{th}^{2}+#sigma_{par}^{2}+#sigma_{num}^{2}})",
                "f");
  leg->AddEntry(boxes[1], "model, prediction (same)", "f");
  leg->Draw();
  f.text(0.10, 0.94, title, 0.035);
  f.save();
}

// alpha_s(Q) of every running form
void alpha_s_forms(const std::string& dir) {
  const auto frozen = [](double q2) {
    return 4 * kPi / (25. / 3. * std::log((q2 + 4 * 0.25) / 0.09));
  };
  const auto apt = [](double q2) {
    const double x = q2 / 0.09;
    if (std::fabs(x - 1) < 1e-6) return 4 * kPi / (25. / 3.) * 0.5;
    return 4 * kPi / (25. / 3.) * (1 / std::log(x) + 1 / (1 - x));
  };
  const auto richardson = [](double q2) {
    return 4 * kPi / (9. * std::log1p(q2 / 0.16));
  };
  const auto gi = [](double q2) {
    const double a[3] = {0.25, 0.15, 0.20};
    const double g[3] = {0.5, std::sqrt(10.) / 2, std::sqrt(1000.) / 2};
    double s = 0;
    for (int k = 0; k < 3; ++k) s += a[k] * std::exp(-q2 / (4 * g[k] * g[k]));
    return s;
  };
  Figure f(dir, "alpha_s_forms", 1000, 650);
  TCanvas& c = f.canvas();
  c.SetLogx();
  c.SetGridy();
  c.SetLeftMargin(0.10);
  c.SetRightMargin(0.03);
  TH1F* h = f.frame1("has", 10, 0.02, 50);
  h->SetMinimum(0);
  h->SetMaximum(1.6);
  h->GetXaxis()->SetTitle("Q (GeV)");
  h->GetYaxis()->SetTitle("#alpha_{s}(Q^{2})");
  plain_log(h->GetXaxis());
  h->Draw("AXIS");
  const std::pair<const char*, std::function<double(double)>> forms[] = {
      {"GI Gaussian sum (C/D, A/B gi)", gi},
      {"frozen, #Lambda = 0.30, M_{g} = 0.50 GeV", frozen},
      {"APT, #Lambda = 0.30 GeV", apt},
      {"Richardson, #Lambda = 0.40 GeV (confining, not fitted)", richardson}};
  TLegend* leg = f.legend(0.12, 0.13, 0.52, 0.40);
  leg->SetFillStyle(0);
  int j = 0;
  for (const auto& [label, form] : forms) {
    TGraph* g = f.make<TGraph>();
    int m = 0;
    for (int k = 0; k < 300; ++k) {
      const double q = 0.02 * std::pow(50 / 0.02, k / 299.0);
      if (form(q * q) < 1.6) g->SetPoint(m++, q, form(q * q));
    }
    g->SetLineColor(colour.col[j++]);
    g->SetLineWidth(2);
    g->Draw("L same");
    leg->AddEntry(g, label, "l");
  }
  leg->Draw();
  f.text(0.96, 0.86, "A/B fit #alpha_{s}(0) with the shape fixed;", 0.028,
         colour.ink2, 31);
  f.text(0.96, 0.81, "C/D 'free' fits the three GI amplitudes", 0.028,
         colour.ink2, 31);
  f.save();
}

void loo_vs_floor(const std::string& dir, const Rows& rows) {
  Figure f(dir, "loo_vs_floor", 1000, 700);
  TCanvas& c = f.canvas();
  c.SetLogx();
  c.SetLogy();
  c.SetGrid();
  c.SetLeftMargin(0.11);
  c.SetRightMargin(0.03);
  TH2F* h = f.frame2("hloo", 10, 1, 500, 10, 1, 500);
  h->GetXaxis()->SetTitle("theory floor #sigma_{th} (MeV)");
  h->GetYaxis()->SetTitle("exact leave-one-out RMS (MeV)");
  plain_log(h->GetXaxis());
  plain_log(h->GetYaxis());
  h->Draw();
  f.line(1, 1, 500, 500, colour.ink2, 2);
  TLegend* leg = f.legend(0.13, 0.75, 0.50, 0.90);
  for (int j = 0; j < 2; ++j) {
    const std::string s = kBoth[j];
    TGraphAsymmErrors* g = f.make<TGraphAsymmErrors>();
    int k = 0;
    for (const auto& r : rows) {
      const double x = cell_number(r, s + "_floor");
      const double y = cell_number(r, s + "_loo_rms");
      if (!std::isfinite(y) || !(x > 0)) continue;
      g->SetPoint(k, std::max(x, 1.05), std::max(y, 1.05));
      const double lo = cell_number(r, s + "_floor_lo");
      const double hi = cell_number(r, s + "_floor_hi");
      // the sampling error of an RMS
      const double ey = y / std::sqrt(2 * cell_number(r, s + "_N"));
      g->SetPointError(k, std::isfinite(lo) ? x - lo : 0,
                       std::isfinite(hi) ? hi - x : 0, std::min(ey, y - 1.0),
                       ey);
      ++k;
    }
    marks(g, j == 0 ? 20 : 21, colour.col[j], 1.1);
    g->Draw("PZ same");
    leg->AddEntry(g, flavour(s).c_str(), "p");
  }
  leg->Draw();
  f.text(0.55, 0.18, "dashed: LOO RMS = #sigma_{th}", 0.03, colour.ink2);
  f.save();
}

// model / PDG for every annihilation width with a PDG value
void widths(const std::string& dir, const Records& runs, const Tags& tags) {
  using Key = std::pair<std::string, std::string>;
  const auto each = [&](const std::string& tag,
                        const std::function<void(const Value&)>& of) {
    for (const auto& s : kBoth)
      if (const Value* w = need_system(need_run(runs, tag), s).find("widths"))
        for (const auto& x : w->items()) of(x);
  };
  std::vector<Key> keys;
  const auto index = [&](const Value& w) {
    const Key k{w.str("label", ""), w.str("process", "")};
    return static_cast<int>(std::find(keys.begin(), keys.end(), k) -
                            keys.begin());
  };
  for (const auto& t : tags)
    each(t, [&](const Value& w) {
      if (truthy(w, "pdg_keV") && index(w) == static_cast<int>(keys.size()))
        keys.emplace_back(w.str("label", ""), w.str("process", ""));
    });
  if (keys.empty()) return;
  const int n = static_cast<int>(keys.size());
  Figure f(dir, "widths", 1200, 650);
  TCanvas& c = f.canvas();
  c.SetLeftMargin(0.08);
  c.SetRightMargin(0.02);
  c.SetBottomMargin(0.22);
  c.SetLogy();
  c.SetGridy();
  TH1F* h = f.frame1("hw", n, 0, n);
  for (int k = 0; k < n; ++k)
    h->GetXaxis()->SetBinLabel(
        k + 1, (tlabel(keys[k].first) +
                (keys[k].second == "gamma gamma" ? " #gamma#gamma" : " ee"))
                   .c_str());
  h->GetXaxis()->SetLabelSize(0.04);
  h->GetXaxis()->LabelsOption("v");
  h->SetMinimum(0.05);
  h->SetMaximum(40);
  h->GetYaxis()->SetTitle("#Gamma(model) / #Gamma(PDG)");
  plain_log(h->GetYaxis());
  h->Draw("AXIS");
  f.line(0, 1, n, 1, colour.ink2, 2);
  const int m = static_cast<int>(tags.size());
  TLegend* leg = f.legend(0.09, 0.90, 0.97, 0.98);
  leg->SetNColumns(m);
  f.text(0.10, 0.85,
         "open: LO;  filled: NLO (#mu = M/2), bar: total error #times "
         "e^{#pm#sigma}, #sigma^{2} = (#sigma_{th}^{2} + "
         "#sigma_{par}^{2})/#Gamma_{NLO}^{2} + "
         "#sigma_{PDG}^{2}/#Gamma_{PDG}^{2}",
         0.03, colour.ink2);
  for (int j = 0; j < m; ++j) {
    TGraph* lo = f.make<TGraph>();
    TGraphAsymmErrors* nlo = f.make<TGraphAsymmErrors>();
    each(tags[j], [&](const Value& w) {
      const int k = index(w);
      if (k == n || !truthy(w, "pdg_keV")) return;
      const double x = k + 0.5 + (j - (m - 1) / 2.0) * 0.15;
      const double pdg = d(w, "pdg_keV"), value = d(w, "nlo_keV");
      lo->SetPoint(lo->GetN(), x, d(w, "lo_keV") / pdg);
      const int at = nlo->GetN();
      const double ratio = value / pdg;
      nlo->SetPoint(at, x, ratio);
      // the full error of the log test, drawn multiplicatively
      const double th = d(w, "nlo_err_th_keV"), par = d(w, "nlo_err_par_keV");
      const double e = d(w, "pdg_err_keV") / pdg;
      const double sg =
          std::sqrt((th * th + par * par) / (value * value) + e * e);
      nlo->SetPointError(at, 0, 0, ratio * (1 - std::exp(-sg)),
                         ratio * (std::exp(sg) - 1));
    });
    marks(lo, 24, colour.col[j % 8], 1.1);
    marks(nlo, 20, colour.col[j % 8], 1.1);
    lo->Draw("P same");
    nlo->Draw("PZ same");
    leg->AddEntry(nlo, describe(tags[j]).c_str(), "p");
  }
  leg->Draw();
  f.save();
}

void pulls(const std::string& dir, const Value& run, const std::string& name) {
  Figure f(dir, name, 900, 600);
  TCanvas& c = f.canvas();
  c.SetLeftMargin(0.11);
  c.SetRightMargin(0.03);
  TH1F* fitted = f.frame1("h" + name, 16, -4, 4);
  TH1F* predicted = f.frame1("hp" + name, 16, -4, 4);
  for (const auto& s : kBoth)
    for (const auto& x : need_system(run, s).at("states").items()) {
      const double p = d(x, "pull");
      if (std::isnan(p)) continue;
      (truthy(x, "in_fit") ? fitted : predicted)
          ->Fill(std::max(-3.99, std::min(3.99, p)));
    }
  fitted->SetFillColor(colour.col[0]);
  fitted->SetLineColor(0);
  predicted->SetFillColor(colour.col[1]);
  predicted->SetLineColor(0);
  THStack* stack = f.make<THStack>(("s" + name).c_str(), "");
  stack->Add(fitted);
  stack->Add(predicted);
  const double peak =
      (fitted->Integral() + predicted->Integral()) * 0.5 / std::sqrt(2 * kPi);
  stack->SetMaximum(1.25 * std::max(stack->GetMaximum(), peak));
  stack->Draw("hist");
  stack->GetXaxis()->SetTitle(
      "pull (leave-one-out for fitted states; outside #pm4 in the end bins)");
  stack->GetYaxis()->SetTitle("states");
  TF1* normal = f.make<TF1>(("f" + name).c_str(), "[0]*exp(-0.5*x*x)", -4, 4);
  normal->SetParameter(0, peak);
  normal->SetLineColor(colour.ink2);
  normal->SetLineStyle(2);
  normal->Draw("same");
  TLegend* leg = f.legend(0.65, 0.75, 0.97, 0.92);
  leg->AddEntry(fitted, "fitted (LOO pull)", "f");
  leg->AddEntry(predicted, "predicted", "f");
  leg->AddEntry(normal, "N(0,1)", "l");
  leg->Draw();
  f.save();
}

// the fitted heavy-quark mass, coupling and string tension across models
void parameters(const std::string& dir, const Records& runs, const Tags& tags) {
  struct Panel {
    const char* name;
    const char* title;
    std::vector<std::string> systems;
  };
  const Panel panels[] = {
      {"m1", "m_{c} (GeV)", {"ccbar"}},
      {"m1", "m_{b} (GeV)", {"bbar"}},
      {"alpha_s", "#alpha_{s} (or #alpha_{s}(0))", {"ccbar", "bbar"}},
      {"b", "b (GeV^{2})", {"ccbar", "bbar"}}};
  const int n = static_cast<int>(tags.size());
  Figure f(dir, "parameters", 1400, 160 + 28 * n);
  TCanvas& c = f.canvas();
  c.Divide(4, 1, 0.002, 0.0);
  for (int ip = 0; ip < 4; ++ip) {
    const Panel& p = panels[ip];
    TVirtualPad* pad = c.cd(ip + 1);
    pad->SetLeftMargin(ip == 0 ? 0.50 : 0.05);
    pad->SetRightMargin(0.04);
    pad->SetBottomMargin(0.16);
    pad->SetTopMargin(0.12);
    pad->SetGridx();
    struct Point {
      int model;
      std::string system;
      double value, error;
    };
    std::vector<Point> points;
    for (int k = 0; k < n; ++k)
      for (const auto& s : p.systems) {
        const Value& a = need_system(need_run(runs, tags[k]), s).at("analysis");
        const int i = analysis::name_index(a, p.name);
        if (i >= 0)
          points.push_back({k, s, numbers_of(a.at("value")).at(i),
                            numbers_of(a.at("sigma")).at(i)});
      }
    if (points.empty()) continue;
    double lo = std::numeric_limits<double>::infinity(), hi = -lo;
    for (const auto& q : points) {
      if (!std::isfinite(q.value) || !std::isfinite(q.error)) continue;
      lo = std::min(lo, q.value - 2 * q.error);
      hi = std::max(hi, q.value + 2 * q.error);
    }
    TH2F* h = f.frame2("hp" + std::string(p.name) + std::to_string(ip), 10, lo,
                       hi, n, 0, n);
    for (int k = 0; k < n; ++k)
      h->GetYaxis()->SetBinLabel(n - k,
                                 ip == 0 ? describe(tags[k]).c_str() : "");
    h->GetYaxis()->SetLabelSize(ip == 0 ? 0.085 : 0);
    h->GetYaxis()->SetTickLength(0);
    h->GetXaxis()->SetTitle(p.title);
    h->GetXaxis()->SetTitleSize(0.06);
    h->GetXaxis()->SetLabelSize(0.05);
    h->GetXaxis()->SetNdivisions(505);
    h->Draw();
    TLegend* leg = nullptr;
    for (int j = 0; j < 2; ++j) {
      if (std::find(p.systems.begin(), p.systems.end(), kBoth[j]) ==
          p.systems.end())
        continue;
      TGraphErrors* g = f.make<TGraphErrors>();
      int m = 0;
      for (const auto& q : points)
        if (q.system == kBoth[j]) {
          g->SetPoint(m, q.value, n - q.model - 0.5 + (j ? 0.12 : -0.12));
          g->SetPointError(m, q.error, 0);
          ++m;
        }
      g->SetMarkerStyle(j == 0 ? 20 : 21);
      g->SetMarkerColor(colour.col[j]);
      g->SetLineColor(colour.col[j]);
      g->SetLineWidth(2);
      g->Draw("PZ same");
      if (ip != 2) continue;
      if (!leg) {
        leg = f.legend(0.30, 0.885, 0.98, 0.995);
        leg->SetNColumns(2);
        leg->SetTextSize(0.06);
      }
      leg->AddEntry(g, flavour(kBoth[j]).c_str(), "p");
    }
    if (leg) leg->Draw();
  }
  c.cd(0);
  f.save();
}

void learning_curves(const std::string& dir, const Records& cv,
                     const Tags& tags) {
  Figure f(dir, "learning_curves", 1300, 560);
  TCanvas& c = f.canvas();
  c.Divide(2, 1, 0.004, 0.0);
  for (int ip = 0; ip < 2; ++ip) {
    TVirtualPad* pad = c.cd(ip + 1);
    pad->SetLeftMargin(0.13);
    pad->SetRightMargin(0.03);
    pad->SetTopMargin(0.16);
    pad->SetBottomMargin(0.13);
    pad->SetLogy();
    pad->SetGridy();
    std::vector<std::pair<std::string, const Value*>> curves;
    double lo = std::numeric_limits<double>::infinity(), hi = -lo;
    for (const auto& t : tags) {
      const Value* run = analysis::find_run(cv, t);
      if (!run) continue;
      const Value* lc =
          need_system(*run, kBoth[ip]).at("analysis").find("learning_curve");
      if (!lc || lc->is_null() || lc->at("train_size").items().empty())
        continue;
      curves.emplace_back(t, lc);
      for (double m : numbers_of(lc->at("train_size"))) {
        lo = std::min(lo, m);
        hi = std::max(hi, m);
      }
    }
    if (curves.empty()) continue;
    TH1F* h = f.frame1("hlc" + std::to_string(ip), 10, lo - 0.5, hi + 0.5);
    h->SetMinimum(0.8);
    h->SetMaximum(100);
    h->GetXaxis()->SetTitle("states in the training set");
    h->GetYaxis()->SetTitle("RMS of model #minus PDG (MeV)");
    plain_log(h->GetYaxis());
    h->Draw("AXIS");
    f.text(0.13, 0.95, flavour(kBoth[ip]), 0.05, colour.ink, 13);
    TLegend* leg = f.legend(0.13, 0.85, 0.97, 0.995);
    leg->SetNColumns(2);
    leg->SetTextSize(0.033);
    for (std::size_t j = 0; j < curves.size(); ++j) {
      const auto size = numbers_of(curves[j].second->at("train_size"));
      for (const auto& [key, line] :
           {std::pair<const char*, int>{"train_rms_GeV", 2},
            {"test_median_GeV", 1}}) {
        const auto v = numbers_of(curves[j].second->at(key));
        TGraph* g = f.make<TGraph>();
        for (std::size_t k = 0; k < std::min(size.size(), v.size()); ++k)
          if (std::isfinite(v[k])) g->SetPoint(g->GetN(), size[k], 1e3 * v[k]);
        g->SetLineColor(colour.col[j % 8]);
        g->SetMarkerColor(colour.col[j % 8]);
        g->SetLineStyle(line);
        g->SetLineWidth(2);
        g->SetMarkerStyle(line == 1 ? 20 : 24);
        g->Draw("LP same");
        if (line == 1)
          leg->AddEntry(g, describe(curves[j].first).c_str(), "lp");
      }
    }
    leg->Draw();
  }
  c.cd(0);
  f.save();
}

void basis_grid(const std::string& dir, const Rows& rows) {
  std::set<std::string> tags;
  std::set<double> r1s, rmaxs;
  for (const auto& r : rows) {
    tags.insert(r.str("tag", ""));
    r1s.insert(cell_number(r, "r1"));
    rmaxs.insert(cell_number(r, "rmax"));
  }
  if (tags.empty()) return;
  Figure f(dir, "basis_grid", 1200, 1000);
  TCanvas& c = f.canvas();
  c.Divide(2, static_cast<int>(tags.size()), 0.004, 0.004);
  gStyle->SetPalette(kBird);
  const auto bin = [](const std::set<double>& s, double v) {
    return static_cast<int>(std::distance(s.begin(), s.find(v))) + 1;
  };
  int it = 0;
  for (const auto& tag : tags) {
    for (int js = 0; js < 2; ++js) {
      TVirtualPad* pad = c.cd(2 * it + js + 1);
      pad->SetLogz();
      pad->SetRightMargin(0.16);
      pad->SetLeftMargin(0.14);
      pad->SetBottomMargin(0.14);
      pad->SetTopMargin(0.10);
      const int nx = static_cast<int>(r1s.size());
      const int ny = static_cast<int>(rmaxs.size());
      TH2F* h = f.frame2("hbg" + std::to_string(it) + std::to_string(js), nx, 0,
                         nx, ny, 0, ny);
      for (double a : r1s)
        h->GetXaxis()->SetBinLabel(bin(r1s, a), num("%g", a).c_str());
      for (double b : rmaxs)
        h->GetYaxis()->SetBinLabel(bin(rmaxs, b), num("%g", b).c_str());
      for (const auto& r : rows) {
        const double excess = cell_number(r, "trace_excess_MeV");
        if (r.str("tag", "") == tag && r.str("system", "") == kBoth[js] &&
            std::isfinite(excess))
          h->SetBinContent(bin(r1s, cell_number(r, "r1")),
                           bin(rmaxs, cell_number(r, "rmax")),
                           std::max(excess, 1e-3));
      }
      h->SetMinimum(1e-3);
      h->GetXaxis()->SetTitle("r_{1} (GeV^{-1})");
      h->GetYaxis()->SetTitle("r_{max} (GeV^{-1})");
      h->GetZaxis()->SetTitle("level sum above the best (MeV)");
      h->GetXaxis()->SetTitleOffset(1.1);
      gStyle->SetPaintTextFormat(".2g");
      h->SetMarkerSize(1.3);
      h->Draw("COLZ TEXT");
      f.text(0.14, 0.93, describe(tag) + ",  " + flavour(kBoth[js]), 0.05,
             colour.ink, 11);
    }
    ++it;
  }
  c.cd(0);
  f.save();
}

void minimizers(const std::string& dir, const Rows& rows) {
  Figure f(dir, "minimizers", 1000, 750);
  TCanvas& c = f.canvas();
  c.SetLogx();
  c.SetLogy();
  c.SetGrid();
  c.SetLeftMargin(0.11);
  c.SetRightMargin(0.03);
  TH2F* h = f.frame2("hmz", 10, 1, 1000, 10, 1, 1000);
  h->GetXaxis()->SetTitle(
      "final #sigma_{th}: best minimum any method found (MeV)");
  h->GetYaxis()->SetTitle("#sigma_{th} reached by one method (MeV)");
  plain_log(h->GetXaxis());
  plain_log(h->GetYaxis());
  h->Draw();
  f.line(1, 1, 1000, 1000, colour.ink2, 2);
  TLegend* leg = f.legend(0.50, 0.24, 0.95, 0.40);
  const std::tuple<const char*, const char*, int> methods[] = {
      {"lm_single_floor", "Levenberg-Marquardt, default start", 20},
      {"lm_multistart_floor", "Levenberg-Marquardt, best of 9 starts", 21},
      {"minuit_floor", "Minuit2 Migrad, default start", 25}};
  int j = 0;
  for (const auto& [key, label, mark] : methods) {
    TGraph* g = f.make<TGraph>();
    int k = 0;
    for (const auto& r : rows) {
      const double x = cell_number(r, "final_floor"), y = cell_number(r, key);
      if (std::isfinite(x) && std::isfinite(y))
        g->SetPoint(k++, std::max(x, 1.05), std::max(y, 1.05));
    }
    g->SetMarkerStyle(mark);
    g->SetMarkerColor(colour.col[j++]);
    g->SetMarkerSize(1.2);
    g->Draw("P same");
    leg->AddEntry(g, label, "p");
  }
  leg->Draw();
  f.text(0.50, 0.18, "above the diagonal: stuck in a local minimum", 0.03,
         colour.ink2);
  f.save();
}

void error_methods(const std::string& dir, const Rows& all) {
  Rows rows;
  for (const auto& r : all)
    if (std::isfinite(cell_number(r, "bootstrap")) &&
        cell_number(r, "linear") > 0)
      rows.push_back(r);
  if (rows.empty()) return;
  const int n = static_cast<int>(rows.size()), H = 160 + 20 * n;
  Figure f(dir, "error_methods", 1000, H);
  TCanvas& c = f.canvas();
  c.SetLeftMargin(0.36);
  c.SetRightMargin(0.03);
  c.SetTopMargin(60.0 / H);
  c.SetBottomMargin(100.0 / H);
  c.SetGridx();
  TH2F* h = f.frame2("hem", 10, 0, 3, n, 0, n);
  const std::map<std::string, std::string> names{{"m1", "m_{Q}"},
                                                 {"alpha_s", "#alpha_{s}"},
                                                 {"sigma", "#sigma"},
                                                 {"sigma0", "#sigma_{0}"}};
  for (int k = 0; k < n; ++k) {
    const double rhat = cell_number(rows[k], "mcmc_rhat");
    const std::string flag =
        std::isfinite(rhat) && rhat > 1.1
            ? "  (MCMC #hat{R} = " + num("%.1f", rhat) + ")"
            : "";
    const std::string p = rows[k].str("param", "");
    const std::string label = describe(rows[k].str("tag", "")) + "  " +
                              flavour(rows[k].str("system", "")) + "  " +
                              (names.count(p) ? names.at(p) : p) + flag;
    h->GetYaxis()->SetBinLabel(n - k, label.c_str());
  }
  pixel_axes(h, 14, 20, 22, 1.5);
  h->GetXaxis()->SetTitle("error / linear (J^{T}J)^{-1} error");
  h->Draw();
  f.line(1, 0, 1, n, colour.ink2, 2);
  TLegend* leg = f.legend(0.36, 1 - 55.0 / H, 0.97, 1 - 8.0 / H);
  leg->SetTextFont(43);
  leg->SetTextSize(20);
  leg->SetNColumns(3);
  const std::tuple<std::string, const char*, int> methods[] = {
      {"minos", "Minos (half width)", 22},
      {"bootstrap", "bootstrap std", 20},
      {"mcmc", "MCMC std", 21}};
  int j = 0;
  for (const auto& [key, label, mark] : methods) {
    TGraph* g = f.make<TGraph>();
    int m = 0;
    for (int k = 0; k < n; ++k) {
      const double v = key == "minos"
                           ? 0.5 * (cell_number(rows[k], "minos_hi") -
                                    cell_number(rows[k], "minos_lo"))
                           : cell_number(rows[k], key);
      if (std::isfinite(v))
        g->SetPoint(m++, std::min(2.95, v / cell_number(rows[k], "linear")),
                    n - k - 0.5);
    }
    g->SetMarkerStyle(mark);
    g->SetMarkerColor(colour.col[j++]);
    g->SetMarkerSize(1.1);
    g->Draw("P same");
    leg->AddEntry(g, label, "p");
  }
  leg->Draw();
  f.save();
}

void criteria_tau(const std::string& dir, const analysis::Agreement& a) {
  const int n = static_cast<int>(a.names.size());
  Figure f(dir, "criteria_tau", 1000, 900);
  TCanvas& c = f.canvas();
  c.SetLeftMargin(0.27);
  c.SetBottomMargin(0.27);
  c.SetRightMargin(0.13);
  c.SetTopMargin(0.04);
  TH2F* h = f.frame2("htau", n, 0, n, n, 0, n);
  for (int i = 0; i < n; ++i) {
    h->GetXaxis()->SetBinLabel(i + 1, a.names[i].c_str());
    h->GetYaxis()->SetBinLabel(i + 1, a.names[i].c_str());
    for (int j = 0; j < n; ++j) h->SetBinContent(i + 1, j + 1, a.tau(i, j));
  }
  h->SetMinimum(-1);
  h->SetMaximum(1);
  h->GetXaxis()->LabelsOption("v");
  for (TAxis* ax : {h->GetXaxis(), h->GetYaxis()}) {
    ax->SetLabelFont(43);
    ax->SetLabelSize(17);
  }
  h->GetZaxis()->SetLabelSize(0.03);
  // a diverging palette through a neutral midpoint (tau = 0)
  double stops[3] = {0.0, 0.5, 1.0};
  double red[3] = {0.92, 0.95, 0.16};
  double green[3] = {0.41, 0.95, 0.47};
  double blue[3] = {0.20, 0.95, 0.84};
  TColor::CreateGradientColorTable(3, stops, red, green, blue, 99);
  h->SetMarkerSize(1.1);
  gStyle->SetPaintTextFormat(".2f");
  h->Draw("COLZ TEXT");
  f.save();
  gStyle->SetPalette(kBird);
}

// the weight each criterion gives each physical model
void model_weights(const std::string& dir, const Rows& rows,
                   const std::vector<std::string>& keys) {
  const int n = static_cast<int>(rows.size()), H = 160 + 30 * n;
  Figure f(dir, "model_weights", 1000, H);
  TCanvas& c = f.canvas();
  c.SetLeftMargin(0.26);
  c.SetRightMargin(0.03);
  c.SetTopMargin(70.0 / H);
  c.SetBottomMargin(90.0 / H);
  c.SetGridx();
  TH2F* h = f.frame2("hwts", 10, 0, 0.6, n, 0, n);
  for (int k = 0; k < n; ++k)
    h->GetYaxis()->SetBinLabel(n - k, describe(rows[k].str("tag", "")).c_str());
  pixel_axes(h, 16, 18, 20, 1.6);
  h->GetXaxis()->SetTitle("model weight");
  h->Draw();
  TLegend* leg = f.legend(0.26, 1 - 62.0 / H, 0.97, 1 - 6.0 / H);
  leg->SetNColumns(3);
  leg->SetTextFont(43);
  leg->SetTextSize(16);
  const int mark[6] = {20, 21, 22, 23, 33, 34};
  const int m = static_cast<int>(keys.size());
  for (int j = 0; j < m; ++j) {
    TGraph* g = f.make<TGraph>();
    int at = 0;
    for (int k = 0; k < n; ++k) {
      const double v = cell_number(rows[k], keys[j]);
      if (std::isfinite(v))
        g->SetPoint(at++, std::min(v, 0.595),
                    n - k - 0.5 + 0.12 * (j - (m - 1) / 2.0));
    }
    g->SetMarkerStyle(mark[j % 6]);
    g->SetMarkerColor(colour.col[j % 8]);
    g->SetMarkerSize(1.2);
    g->Draw("P same");
    leg->AddEntry(g, keys[j].c_str(), "p");
  }
  leg->Draw();
  f.save();
}

// averaged prediction minus PDG for every unfitted state, per weighting
void averaged(const std::string& dir, const Rows& rows,
              const std::vector<std::string>& keys) {
  const int n = static_cast<int>(rows.size());
  Figure f(dir, "averaged_predictions", 1200, 600);
  TCanvas& c = f.canvas();
  c.SetBottomMargin(0.24);
  c.SetLeftMargin(0.08);
  c.SetRightMargin(0.02);
  c.SetTopMargin(0.10);
  c.SetGridy();
  double lo = std::numeric_limits<double>::infinity(), hi = -lo;
  for (const auto& r : rows)
    for (const auto& k : keys) {
      const double v = cell_number(r, k + "_diff");
      const double u = cell_number(r, k + "_unc");
      if (!std::isfinite(v) || !std::isfinite(u)) continue;
      lo = std::min(lo, v - u);
      hi = std::max(hi, v + u);
    }
  TH1F* h = f.frame1("havg", n, 0, n);
  for (int i = 0; i < n; ++i)
    h->GetXaxis()->SetBinLabel(i + 1, tlabel(rows[i].str("state", "")).c_str());
  h->SetMinimum(lo - 10);
  h->SetMaximum(hi + 10);
  h->GetXaxis()->LabelsOption("v");
  h->GetXaxis()->SetLabelSize(0.045);
  h->GetYaxis()->SetTitle("averaged model #minus PDG (MeV)");
  h->GetYaxis()->SetTitleOffset(0.8);
  h->Draw("AXIS");
  f.line(0, 0, n, 0, colour.ink2);
  const std::map<std::string, std::string> names{{"AICc", "AICc weights"},
                                                 {"pBMA", "pseudo-BMA (LOO)"},
                                                 {"stack", "stacking (LOO)"},
                                                 {"equal", "equal weights"}};
  const int m = static_cast<int>(keys.size());
  TLegend* leg = f.legend(0.08, 0.91, 0.98, 0.99);
  leg->SetNColumns(m);
  for (int j = 0; j < m; ++j) {
    TGraphErrors* g = f.make<TGraphErrors>();
    for (int i = 0; i < n; ++i) {
      g->SetPoint(i, i + 0.5 + 0.15 * (j - (m - 1) / 2.0),
                  cell_number(rows[i], keys[j] + "_diff"));
      g->SetPointError(i, 0, cell_number(rows[i], keys[j] + "_unc"));
    }
    marks(g, 20 + j, colour.col[j % 8], 1.0);
    g->SetLineWidth(2);
    g->Draw("PZ same");
    leg->AddEntry(
        g, (names.count(keys[j]) ? names.at(keys[j]) : keys[j]).c_str(), "p");
  }
  leg->Draw();
  f.save();
}

// the four goodness-of-fit p-values of every model against alpha = 0.05
void selection(const std::string& dir, const Rows& rows) {
  const std::pair<const char*, const char*> keys[6] = {
      {"p_mass_ccbar", "masses c#bar{c}"},
      {"p_mass_bbar", "masses b#bar{b}"},
      {"p_lin_decay_ccbar", "decays c#bar{c} (linear)"},
      {"p_lin_decay_bbar", "decays b#bar{b} (linear)"},
      {"p_decay_ccbar", "decays c#bar{c} (log)"},
      {"p_decay_bbar", "decays b#bar{b} (log)"}};
  const int n = static_cast<int>(rows.size()), H = 150 + 24 * n;
  Figure f(dir, "selection", 1100, H);
  TCanvas& c = f.canvas();
  c.SetLeftMargin(0.30);
  c.SetRightMargin(0.04);
  c.SetTopMargin(80.0 / H);
  c.SetBottomMargin(90.0 / H);
  c.SetLogx();
  c.SetGridx();
  TH2F* h = f.frame2("hsel", 10, 1e-6, 1.5, n, 0, n);
  h->GetXaxis()->SetTitle("p-value (Pearson #chi^{2})");
  for (int k = 0; k < n; ++k)
    h->GetYaxis()->SetBinLabel(
        n - k, (describe(rows[k].str("tag", "")) +
                (rows[k].str("verdict", "") == "pass" ? "  [pass]" : ""))
                   .c_str());
  for (TAxis* ax : {h->GetXaxis(), h->GetYaxis()}) {
    ax->SetLabelFont(43);
    ax->SetTitleFont(43);
  }
  h->GetYaxis()->SetLabelSize(15);
  h->GetYaxis()->SetTickLength(0);
  h->GetXaxis()->SetLabelSize(18);
  h->GetXaxis()->SetTitleSize(20);
  h->GetXaxis()->SetTitleOffset(1.6);
  h->Draw();
  f.line(0.05, 0, 0.05, n, colour.ink2, 2);
  TLegend* leg = f.legend(0.31, 1 - 75.0 / H, 0.96, 1 - 4.0 / H);
  leg->SetNColumns(3);
  leg->SetTextFont(43);
  leg->SetTextSize(15);
  const int filled[6] = {20, 21, 22, 23, 33, 34};
  const int open[6] = {24, 25, 26, 32, 27, 28};
  for (int j = 0; j < 6; ++j)
    for (const bool physics : {true, false}) {
      TGraph* g = f.make<TGraph>();
      for (int k = 0; k < n; ++k) {
        bool gate2 = true;
        for (const auto& x : rows[k].at("fails").items())
          gate2 = gate2 && (x.str().starts_with("mass_") ||
                            x.str().starts_with("decay_"));
        const double v = cell_number(rows[k], keys[j].first);
        if (std::isfinite(v) && gate2 == physics)
          g->SetPoint(g->GetN(), std::max(v, 1.1e-6),
                      n - k - 0.5 + (j - 2.5) * 0.12);
      }
      g->SetMarkerStyle(physics ? filled[j] : open[j]);
      g->SetMarkerColor(colour.col[j]);
      g->SetMarkerSize(1.0);
      if (g->GetN()) g->Draw("P same");
      if (physics) leg->AddEntry(g, keys[j].second, "p");
    }
  leg->Draw();
  TLatex* note = f.text(0.01, 12.0 / H,
                        "filled: physics checks (gate 2) passed;  open: "
                        "failed;  dashed: #alpha = 0.05 (before Holm)",
                        14, colour.ink2);
  note->SetTextFont(43);
  f.save();
}

// forest plot of the theory floors with their 68 % and 95 % intervals
void floor_intervals(const std::string& dir, const Rows& rows) {
  Tags tags;
  for (const auto& r : rows)
    if (std::find(tags.begin(), tags.end(), r.str("tag", "")) == tags.end())
      tags.push_back(r.str("tag", ""));
  const int n = static_cast<int>(tags.size()), H = 150 + 24 * n;
  Figure f(dir, "floor_intervals", 1300, H);
  TCanvas& c = f.canvas();
  c.Divide(2, 1, 0.002, 0.0);
  for (int ip = 0; ip < 2; ++ip) {
    TVirtualPad* pad = c.cd(ip + 1);
    pad->SetLogx();
    pad->SetGridx();
    pad->SetLeftMargin(ip == 0 ? 0.42 : 0.04);
    pad->SetRightMargin(0.03);
    pad->SetTopMargin(50.0 / H);
    pad->SetBottomMargin(90.0 / H);
    std::map<std::string, const Value*> of;
    double lo = std::numeric_limits<double>::infinity(), hi = -lo;
    for (const auto& r : rows)
      if (r.str("system", "") == kBoth[ip]) {
        of[r.str("tag", "")] = &r;
        lo = std::min(lo, cell_number(r, "ci95_lo"));
        hi = std::max(hi, cell_number(r, "ci95_hi"));
      }
    TH2F* h = f.frame2("hfi" + std::to_string(ip), 10, std::max(lo * 0.8, 0.3),
                       hi * 1.25, n, 0, n);
    h->GetXaxis()->SetTitle(
        (flavour(kBoth[ip]) + ": #sigma_{th} (MeV), 68 % and 95 % CL").c_str());
    plain_log(h->GetXaxis());
    for (int k = 0; k < n; ++k)
      h->GetYaxis()->SetBinLabel(n - k,
                                 ip == 0 ? describe(tags[k]).c_str() : "");
    for (TAxis* ax : {h->GetXaxis(), h->GetYaxis()}) {
      ax->SetLabelFont(43);
      ax->SetTitleFont(43);
    }
    h->GetYaxis()->SetLabelSize(15);
    h->GetYaxis()->SetTickLength(0);
    h->GetXaxis()->SetLabelSize(18);
    h->GetXaxis()->SetTitleSize(20);
    h->GetXaxis()->SetTitleOffset(1.8);
    h->Draw();
    for (const auto& [level, width] :
         {std::pair<std::string, int>{"95", 1}, {"68", 5}}) {
      TGraphAsymmErrors* g = f.make<TGraphAsymmErrors>();
      for (int k = 0; k < n; ++k) {
        if (!of.count(tags[k])) continue;
        const Value& r = *of[tags[k]];
        const double floor = cell_number(r, "floor");
        const int at = g->GetN();
        g->SetPoint(at, floor, n - k - 0.5);
        g->SetPointError(at, floor - cell_number(r, "ci" + level + "_lo"),
                         cell_number(r, "ci" + level + "_hi") - floor, 0, 0);
      }
      g->SetLineColor(colour.col[ip]);
      g->SetLineWidth(width);
      g->SetMarkerStyle(20);
      g->SetMarkerSize(0.9);
      g->SetMarkerColor(colour.ink);
      g->Draw("PZ same");
    }
  }
  c.cd(0);
  f.save();
}

// u(r) = r R(r) of the S and P states, rebuilt from the logged expansion, and
// the width of their 68 % parametric band
void wavefunctions(const std::string& dir, const Value& run,
                   const std::string& title) {
  Figure f(dir, "wavefunctions", 1300, 820);
  TCanvas& c = f.canvas();
  constexpr double hbarc = 0.1973269804;
  for (int ip = 0; ip < 2; ++ip) {
    const Value* s = system_of(run, kBoth[ip]);
    if (!s || !s->find("basis")) continue;
    const std::string id = std::to_string(ip);
    c.cd();  // the pads belong to the canvas, not to the previous column
    // owned by the canvas
    auto* top =
        new TPad(("wft" + id).c_str(), "", ip * 0.5, 0.34, (ip + 1) * 0.5, 1.0);
    auto* bottom =
        new TPad(("wfb" + id).c_str(), "", ip * 0.5, 0.0, (ip + 1) * 0.5, 0.34);
    for (TPad* pad : {top, bottom}) {
      pad->SetLeftMargin(0.13);
      pad->SetRightMargin(0.03);
      pad->SetBit(kCanDelete);
      pad->Draw();
    }
    top->SetBottomMargin(0.02);
    top->SetTopMargin(0.08);
    bottom->SetTopMargin(0.03);
    bottom->SetBottomMargin(0.30);
    const Value& basis = s->at("basis");
    const auto nu = numbers_of(basis.at("nu_GeV2"));
    std::vector<const Value*> pick;
    for (const auto& x : s->at("states").items()) {
      const Value* w = x.find("wavefunction");
      const std::string channel = x.str("channel", ""),
                        label = x.str("label", "");
      if (w && !w->is_null() &&
          (((channel == "3S1" || channel == "3P2") && truthy(x, "in_fit")) ||
           label == "psi(4040)" || label == "Upsilon(4S)"))
        pick.push_back(&x);
    }
    const double rmax = ip == 0 ? 2.0 : 1.4;
    top->cd();
    TH1F* h = f.frame1("hwf" + id, 10, 0, rmax);
    h->SetMinimum(-0.9);
    h->SetMaximum(1.6);
    h->GetXaxis()->SetLabelSize(0);
    h->GetYaxis()->SetTitle("u(r) = r R(r)  (GeV^{1/2})");
    h->GetYaxis()->SetTitleSize(0.05);
    h->GetYaxis()->SetLabelSize(0.045);
    h->Draw("AXIS");
    f.line(0, 0, rmax, 0, colour.ink2);
    TLegend* leg = f.legend(0.55, 0.58, 0.97, 0.90);
    leg->SetHeader(
        (std::string(ip == 0 ? "charmonium" : "bottomonium") + ", " + title)
            .c_str());
    bottom->cd();
    TH1F* hb = f.frame1("hwfb" + id, 10, 0, rmax);
    hb->SetMinimum(0);
    hb->SetMaximum(0.12);
    hb->GetXaxis()->SetTitle("r (fm)");
    hb->GetXaxis()->SetTitleSize(0.10);
    hb->GetXaxis()->SetLabelSize(0.09);
    hb->GetYaxis()->SetTitle("68 % band / max|u|");
    hb->GetYaxis()->SetTitleSize(0.085);
    hb->GetYaxis()->SetTitleOffset(0.7);
    hb->GetYaxis()->SetLabelSize(0.08);
    hb->GetYaxis()->SetNdivisions(504);
    hb->Draw("AXIS");
    for (std::size_t j = 0; j < std::min<std::size_t>(pick.size(), 6); ++j) {
      const Value& x = *pick[j];
      const int col = colour.col[j];
      const auto& parts = x.at("wavefunction").at("components").items();
      const Value* dominant = &parts.at(0);
      for (const auto& q : parts)
        if (d(q, "weight") > d(*dominant, "weight")) dominant = &q;
      const int L = dominant->at("L").integer();
      const auto norm = numbers_of(basis.at("norm_by_L").at(std::to_string(L)));
      const auto coefficients = numbers_of(dominant->at("c"));
      constexpr int n = 600;
      std::vector<double> r(n), u(n);
      double largest = 0;
      for (int i = 0; i < n; ++i) {
        r[i] = 1e-3 + i * ((rmax / hbarc - 1e-3) / (n - 1));
        u[i] = r[i] * analysis::radial_value(nu, norm, coefficients, L, r[i]);
        largest = std::max(largest, std::fabs(u[i]));
      }
      double sign = 1;  // u > 0 at small r
      for (double v : u)
        if (std::fabs(v) > 1e-3 * largest) {
          sign = v > 0 ? 1 : -1;
          break;
        }
      std::vector<double> fm(n);
      for (int i = 0; i < n; ++i) {
        fm[i] = r[i] * hbarc;
        u[i] *= sign;
      }
      top->cd();
      TGraph* g = f.make<TGraph>(n, fm.data(), u.data());
      g->SetLineColor(col);
      g->SetLineWidth(2);
      g->Draw("L same");
      leg->AddEntry(g, tlabel(x.str("label", "")).c_str(), "l");
      const Value* band = x.find("wavefunction_band");
      if (!band || band->is_null()) continue;
      const auto rb = numbers_of(band->at("r_fm"));
      const auto lo = numbers_of(band->at("u_q16"));
      const auto hi = numbers_of(band->at("u_q84"));
      double centre = 1e-12;
      for (double v : numbers_of(band->at("u_central")))
        centre = std::max(centre, std::fabs(v));
      TGraph* gb = f.make<TGraph>();
      for (std::size_t i = 0; i < rb.size(); ++i)
        if (rb[i] <= rmax)
          gb->SetPoint(gb->GetN(), rb[i],
                       std::fabs(hi.at(i) - lo.at(i)) / centre);
      gb->SetLineColor(col);
      gb->SetLineWidth(2);
      bottom->cd();
      gb->Draw("L same");
    }
    top->cd();
    leg->Draw();
  }
  c.cd();
  f.save();
}

// out-of-sample |model - PDG| against the size and the velocity of each state
void limits(const std::string& dir, const Rows& rows, const Tags& tags) {
  struct Panel {
    const char* key;
    const char* title;
    double lo, hi;
  };
  const Panel panels[2] = {
      {"r_rms_fm", "r_{rms} (fm)", 0.0, 1.8},
      {"v2", "#LTv^{2}#GT = #LTp^{2}#GT/m_{Q}^{2}", 0.0, 0.4}};
  Figure f(dir, "model_limits", 1300, 560);
  TCanvas& c = f.canvas();
  c.Divide(2, 1, 0.004, 0.0);
  for (int ip = 0; ip < 2; ++ip) {
    const Panel& p = panels[ip];
    TVirtualPad* pad = c.cd(ip + 1);
    pad->SetLogy();
    pad->SetGridy();
    pad->SetLeftMargin(0.13);
    pad->SetRightMargin(0.03);
    pad->SetTopMargin(0.14);
    pad->SetBottomMargin(0.13);
    TH1F* h = f.frame1("hlim" + std::to_string(ip), 10, p.lo, p.hi);
    h->SetMinimum(0.05);
    h->SetMaximum(400);
    h->GetXaxis()->SetTitle(p.title);
    h->GetYaxis()->SetTitle("out-of-sample |M_{model} #minus M_{PDG}| (MeV)");
    plain_log(h->GetYaxis());
    h->Draw("AXIS");
    TLegend* leg = f.legend(0.13, 0.87, 0.97, 0.995);
    leg->SetNColumns(2);
    leg->SetTextSize(0.032);
    for (std::size_t j = 0; j < tags.size(); ++j)
      for (const bool fitted : {true, false}) {
        TGraphAsymmErrors* g = f.make<TGraphAsymmErrors>();
        for (const auto& r : rows) {
          if (r.str("tag", "") != tags[j] || truthy(r, "in_fit") != fitted)
            continue;
          const double y =
              std::max(std::fabs(cell_number(r, "resid_oos_MeV")), 0.06);
          const int at = g->GetN();
          g->SetPoint(at, cell_number(r, p.key), y);
          const double e = cell_number(r, "err_MeV");
          g->SetPointError(at, 0, 0, std::min(e, y - 0.05), e);
        }
        marks(g, fitted ? 20 : 24, colour.col[j % 8], 1.1);
        if (g->GetN()) g->Draw("PZ same");
        if (fitted) leg->AddEntry(g, describe(tags[j]).c_str(), "p");
      }
    if (ip == 0) {
      f.line(analysis::kStringBreakingFm, 0.05, analysis::kStringBreakingFm,
             400, colour.ink2, 2);
      f.text(analysis::kStringBreakingFm + 0.02, 0.1,
             "string breaking (lattice)", 0.032, colour.ink2, 11, false);
    }
    leg->Draw();
  }
  c.cd(0);
  f.save();
}

}  // namespace

int write_figures(const analysis::Report& report,
                  const analysis::Sweeps& sweeps, const std::string& out) {
  style();
  const std::string dir = out + "/figures";
  fs::create_directories(dir);
  const auto count = [&] {
    int n = 0;
    for (const auto& e : fs::directory_iterator(dir))
      n += e.path().extension() == ".pdf";
    return n;
  };
  const Records& main = sweeps.main;
  const Tags& phys = report.physical;
  const std::string& chosen = report.selected;
  const auto first = [&](std::size_t n) {
    return Tags(phys.begin(), phys.begin() + std::min(n, phys.size()));
  };
  const auto have = [&](const char* table) {
    return !report.table(table).empty();
  };
  if (have("selection")) selection(dir, report.table("selection"));
  if (have("goodness_of_fit"))
    floor_intervals(dir, report.table("goodness_of_fit"));
  ranking(dir, report.table("ranking"));
  loo_vs_floor(dir, report.table("ranking"));
  alpha_s_forms(dir);
  if (!phys.empty()) {
    residuals(dir, main, first(4), "ccbar", "residuals_ccbar");
    residuals(dir, main, first(4), "bbar", "residuals_bbar");
    spectrum(dir, need_run(main, chosen), "ccbar", "spectrum_ccbar",
             "charmonium, " + describe(chosen));
    spectrum(dir, need_run(main, chosen), "bbar", "spectrum_bbar",
             "bottomonium, " + describe(chosen));
    pulls(dir, need_run(main, chosen), "pulls_best");
    parameters(dir, main, first(10));
  }
  if (have("minimizers")) minimizers(dir, report.table("minimizers"));
  if (have("error_methods")) error_methods(dir, report.table("error_methods"));
  if (have("kfold")) learning_curves(dir, sweeps.cv, first(4));
  if (have("basis_grid")) basis_grid(dir, report.table("basis_grid"));
  if (have("model_weights"))
    model_weights(dir, report.table("model_weights"), report.weight_names);
  if (have("averaged_predictions"))
    averaged(dir, report.table("averaged_predictions"), report.average_names);
  if (!report.agreement.names.empty()) criteria_tau(dir, report.agreement);
  if (have("widths")) {
    Tags tags{chosen};
    for (const auto& t : phys)
      if (t != chosen && tags.size() < 4) tags.push_back(t);
    widths(dir, main, tags);
  }
  wavefunctions(dir, need_run(main, chosen), describe(chosen));
  if (have("limits_states")) {
    Tags tags;
    for (const std::string t :
         {"A-apt-coff-smeared", "C-const-coff-s", "D-const-coff-s"})
      if (std::find(phys.begin(), phys.end(), t) != phys.end())
        tags.push_back(t);
    limits(dir, report.table("limits_states"), tags);
  }
  return count();
}

void write_root_file(const analysis::Report& report,
                     const analysis::Sweeps& sweeps, const std::string& path) {
  style();
  TFile file(path.c_str(), "RECREATE");
  if (file.IsZombie()) throw std::runtime_error("cannot write " + path);
  TTree fits("fits", "one entry per configuration and system");
  TTree states("states", "one entry per configuration and PDG state");
  fits.SetDirectory(&file);
  states.SetDirectory(&file);
  std::string tag, system, label, channel;
  double floor = 0, chi2 = 0, cond = 0, loo = 0, pred = 0;
  double pdg = 0, model = 0, par = 0, numerical = 0, pull = 0;
  int N = 0, p = 0, in_fit = 0, n = 0;
  fits.Branch("tag", &tag);
  fits.Branch("system", &system);
  fits.Branch("floor", &floor, "floor/D");
  fits.Branch("chi2", &chi2, "chi2/D");
  fits.Branch("cond", &cond, "cond/D");
  fits.Branch("loo_rms", &loo, "loo_rms/D");
  fits.Branch("pred_rms", &pred, "pred_rms/D");
  fits.Branch("N", &N, "N/I");
  fits.Branch("p", &p, "p/I");
  states.Branch("tag", &tag);
  states.Branch("system", &system);
  states.Branch("label", &label);
  states.Branch("channel", &channel);
  states.Branch("pdg", &pdg, "pdg/D");
  states.Branch("model", &model, "model/D");
  states.Branch("sig_par", &par, "sig_par/D");
  states.Branch("sig_num", &numerical, "sig_num/D");
  states.Branch("pull", &pull, "pull/D");
  states.Branch("in_fit", &in_fit, "in_fit/I");
  states.Branch("n", &n, "n/I");
  for (const auto& r : report.table("ranking")) {
    const Value& run = need_run(sweeps.main, r.str("tag", ""));
    for (const std::string name : {"ccbar", "bbar", "bc"}) {
      const Value* s = system_of(run, name);
      if (!s) continue;
      tag = r.str("tag", "");
      system = name;
      if (name != "bc") {
        floor = cell_number(r, name + "_floor");
        chi2 = cell_number(r, name + "_chi2");
        cond = cell_number(r, name + "_cond");
        loo = cell_number(r, name + "_loo_rms");
        pred = cell_number(r, name + "_pred_rms");
        N = static_cast<int>(cell_number(r, name + "_N"));
        p = static_cast<int>(cell_number(r, name + "_p"));
        fits.Fill();
      }
      for (const auto& x : s->at("states").items()) {
        label = x.str("label", "");
        channel = x.str("channel", "");
        pdg = d(x, "pdg_GeV");
        model = d(x, "model_GeV");
        par = d(x, "sigma_par_GeV");
        numerical = d(x, "sigma_num_GeV");
        pull = std::isnan(d(x, "pull")) ? 0.0 : d(x, "pull");
        in_fit = truthy(x, "in_fit");
        n = x.at("n").integer();
        states.Fill();
      }
    }
  }
  file.Write();
}

}  // namespace qgem::figures
