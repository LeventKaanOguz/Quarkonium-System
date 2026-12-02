(* Symbolic and high-precision checks of the smeared-potential formulas of the
   paper's appendix and of src/me/smeared.cpp (v1.3.0 audit).
   Run: wolframscript -file docs/audit/smearing_formulas.wl
   Expected output: {0, 0, 0} and two lists of numbers below 1e-15. *)

(* 3D smearing of a radial f with rho(s) = (sig/Sqrt[Pi])^3 Exp[-sig^2 s^2]:
   ft(r) = sig/(Sqrt[Pi] r) Int_0^Inf rp f(rp) (E^{-sig^2 (r-rp)^2} - E^{-sig^2 (r+rp)^2}) drp *)
smear[f_] := Assuming[r > 0 && sig > 0,
   Simplify[sig/(Sqrt[Pi] r) Integrate[rp f[rp] (Exp[-sig^2 (r - rp)^2] - Exp[-sig^2 (r + rp)^2]), {rp, 0, Infinity}]]];
paper = Exp[-sig^2 r^2]/(Sqrt[Pi] sig) + (r + 1/(2 sig^2 r)) Erf[sig r];       (* r tilde *)
paperD = (1 - 1/(2 sig^2 r^2)) Erf[sig r] + Exp[-sig^2 r^2]/(Sqrt[Pi] sig r);   (* r tilde' *)
Print[{FullSimplify[smear[#1 &] - paper, r > 0 && sig > 0],
       FullSimplify[D[paper, r] - paperD, r > 0 && sig > 0],
       FullSimplify[smear[1/#1 &] - Erf[sig r]/r, r > 0 && sig > 0]}];

(* smeared screened exponential (a = mu/2 sig^2, beta = mu/2 sig): stable form and its derivative *)
erfcx[z_] := Exp[z^2] Erfc[z];
eS[r_, mu_, sig_] := Module[{a = mu/(2 sig^2), b = mu/(2 sig)},
   1/(2 r) ((r - a) Exp[b^2 - mu r] Erfc[b - sig r] + (r + a) Exp[-sig^2 r^2] erfcx[b + sig r])];
dS[r_, mu_, sig_] := Module[{a = mu/(2 sig^2), b = mu/(2 sig)},
   -eS[r, mu, sig]/r - mu/(Sqrt[Pi] sig r) Exp[-sig^2 r^2] +
    Exp[b^2]/(2 r) ((1 - mu (r - a)) Exp[-mu r] Erfc[b - sig r] + (1 + mu (r + a)) Exp[mu r] Erfc[b + sig r])];
direct[r_?NumericQ, mu_?NumericQ, sig_?NumericQ] :=
  sig/(Sqrt[Pi] r) NIntegrate[rp Exp[-mu rp] (Exp[-sig^2 (r - rp)^2] - Exp[-sig^2 (r + rp)^2]), {rp, 0, Infinity},
    WorkingPrecision -> 30, PrecisionGoal -> 20];
pts = {{3/10, 1/10, 3/2}, {2, 2/5, 4/5}, {15/2, 3/20, 3}, {1/20, 6/5, 11/5}};
Print[Table[N[eS[p[[1]], p[[2]], p[[3]]]/direct @@ N[p, 30] - 1, 3], {p, pts}]];
Print[Table[With[{h = 10^-8}, N[dS @@ N[p, 40]/((eS[p[[1]] + h, p[[2]], p[[3]]] - eS[p[[1]] - h, p[[2]], p[[3]]])/(2 h)) - 1, 3]], {p, pts}]];
