(* Checks of the multiquark notes (docs/notes/multiquark_gem_notes.tex,
   Appendix "Checks in the Wolfram Language"). Run:
     wolframscript -file docs/audit/multiquark_checks.wl
   Every Print is followed by the value it must show. *)

(* ---------------- W1, W2: correlated-Gaussian matrix elements ---------------- *)
SeedRandom[7];
rndSPD[] := Module[{m = RandomReal[{-1, 1}, {2, 2}]}, m.Transpose[m] + 0.5 IdentityMatrix[2]];
A = rndSPD[]; B = rndSPD[]; Lam = DiagonalMatrix[{0.8, 1.3}];
C2 = A + B; xs = {x1, x2};
phiA = Exp[-xs.A.xs/2]; phiB = Exp[-xs.B.xs/2];
ov = NIntegrate[phiA phiB, {x1, -Infinity, Infinity}, {x2, -Infinity, Infinity}];
kin = NIntegrate[(1/2) D[phiA, {xs}].Inverse[Lam].D[phiB, {xs}], {x1, -Infinity, Infinity}, {x2, -Infinity, Infinity}];
w = {0.7, -1.1}; cpar = 1/(w.Inverse[C2].w);
r2 = NIntegrate[(w.xs)^2 phiA phiB, {x1, -Infinity, Infinity}, {x2, -Infinity, Infinity}]/ov;
Print["W1 (all ~1e-8, the quadrature tolerance): ",
  {ov/(2 Pi/Sqrt[Det[C2]]) - 1, kin/ov/((1/2) Tr[A.Inverse[Lam].B.Inverse[C2]]) - 1, r2/(1/cpar) - 1}];
Print["W2 (~1e-16): ", Norm[A.Inverse[C2].B - Inverse[Inverse[A] + Inverse[B]]]];

(* ---------------- W4: one-dimensional Gaussian averages ---------------- *)
avg[f_] := Assuming[c > 0 && tau > 0 && mu > 0 && k > -3 && be >= 0,
   FullSimplify[4 Pi (c/(2 Pi))^(3/2) Integrate[r^2 f Exp[-c r^2/2], {r, 0, Infinity}]]];
Print["W4 (closed forms of eq. 3.6): ",
  {avg[1], avg[r^k], avg[Erf[tau r]/r], avg[Exp[-be r^2]], avg[Exp[-mu r]]}];

(* ---------------- W5, W6: colour ---------------- *)
gm = {{{0,1,0},{1,0,0},{0,0,0}}, {{0,-I,0},{I,0,0},{0,0,0}}, {{1,0,0},{0,-1,0},{0,0,0}},
      {{0,0,1},{0,0,0},{1,0,0}}, {{0,0,-I},{0,0,0},{I,0,0}}, {{0,0,0},{0,0,1},{0,1,0}},
      {{0,0,0},{0,0,-I},{0,I,0}}, (1/Sqrt[3]) {{1,0,0},{0,1,0},{0,0,-2}}};
lam[a_, bar_] := If[bar, -Conjugate[gm[[a]]], gm[[a]]];
op[a_, k_, bars_] := KroneckerProduct @@ Table[If[j == k, lam[a, bars[[j]]], IdentityMatrix[3]], {j, Length[bars]}];
ll[i_, j_, bars_] := Sum[op[a, i, bars].op[a, j, bars], {a, 8}];
casimirTot[bars_] := Sum[With[{F = Sum[op[a, k, bars], {k, Length[bars]}]/2}, F.F], {a, 8}];
singlets[bars_] := Orthogonalize[NullSpace[casimirTot[bars]]];
bq = {False, False, False}; sB = singlets[bq];
Print["W5 baryon: one singlet, every pair -8/3: ",
  {Length[sB], Table[Simplify[Conjugate[sB[[1]]].ll[i, j, bq].sB[[1]]], {i, 1, 2}, {j, i + 1, 3}]}];
(* explicit tetraquark tensors of eq. (4.5); index order a(q1) b(q2) c(qbar3) d(qbar4) *)
tq = {False, False, True, True};
vec[f_] := Flatten[Table[f[a, b, c, d], {a, 3}, {b, 3}, {c, 3}, {d, 3}]];
d3 = vec[(KroneckerDelta[#1, #3] KroneckerDelta[#2, #4] - KroneckerDelta[#1, #4] KroneckerDelta[#2, #3])/Sqrt[12] &];
d6 = vec[(KroneckerDelta[#1, #3] KroneckerDelta[#2, #4] + KroneckerDelta[#1, #4] KroneckerDelta[#2, #3])/Sqrt[24] &];
m11 = vec[KroneckerDelta[#1, #3] KroneckerDelta[#2, #4]/3 &];
Bt = {d3, d6};
matT[i_, j_] := Simplify[Table[Bt[[a]].ll[i, j, tq].Bt[[b]], {a, 2}, {b, 2}]];
Print["W6 tetraquark (12),(13),(14) and Fierz <11|3bar3>, <11|66bar>: ",
  {matT[1, 2], matT[1, 3], matT[1, 4], {m11.d3, m11.d6}}];
(* expected: {{-8/3,0},{0,4/3}}, {{-4/3,-2Sqrt2},{-2Sqrt2,-10/3}}, {{-4/3,2Sqrt2},{2Sqrt2,-10/3}}, {1/Sqrt3, Sqrt[2/3]} *)

(* ---------------- W7: spin, Clebsch-Gordan construction ---------------- *)
pa = {{{0,1},{1,0}}, {{0,-I},{I,0}}, {{1,0},{0,-1}}};
sop[a_, k_, n_] := KroneckerProduct @@ Table[If[j == k, pa[[a]], IdentityMatrix[2]], {j, n}];
ss[i_, j_, n_] := Sum[sop[a, i, n].sop[a, j, n], {a, 3}];
half[m_] := If[m == 1/2, {1, 0}, {0, 1}];
(* Flatten matters: an unflattened outer product interleaves the particles *)
two[s_, m_] := Flatten[Sum[If[Abs[m - m1] <= 1/2, ClebschGordan[{1/2, m1}, {1/2, m - m1}, {s, m}] KroneckerProduct[half[m1], half[m - m1]], 0], {m1, {-1/2, 1/2}}]];
four[s12_, s34_, S_, M_] := Sum[If[Abs[m12] <= s12 && Abs[M - m12] <= s34,
   ClebschGordan[{s12, m12}, {s34, M - m12}, {S, M}] Flatten[KroneckerProduct[two[s12, m12], two[s34, M - m12]]], 0], {m12, -s12, s12}];
three[s12_, S_, M_] := Sum[If[Abs[m12] <= s12 && Abs[M - m12] <= 1/2,
   ClebschGordan[{s12, m12}, {1/2, M - m12}, {S, M}] Flatten[KroneckerProduct[two[s12, m12], half[M - m12]]], 0], {m12, -s12, s12}];
Bs3 = {three[0, 1/2, 1/2], three[1, 1/2, 1/2]};
T1 = {four[0, 1, 1, 1], four[1, 0, 1, 1], four[1, 1, 1, 1]};
Print["W7 baryon S=1/2 (12),(13),(23): ",
  Table[Simplify[Table[Bs3[[a]].ss[i, j, 3].Bs3[[b]], {a, 2}, {b, 2}]], {i, 1, 2}, {j, i + 1, 3}]];
Print["W7 tetraquark S=1 (12),(13): ",
  {Simplify[Table[T1[[a]].ss[1, 2, 4].T1[[b]], {a, 3}, {b, 3}]], Simplify[Table[T1[[a]].ss[1, 3, 4].T1[[b]], {a, 3}, {b, 3}]]}];
