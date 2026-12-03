(* The Wolfram binding against the engine:  wolframscript -file bindings/wolfram/test.wls *)
Get[FileNameJoin[{DirectoryName[$InputFileName], "QuarkStructures.wl"}]];
al1 = <|"family" -> "AL1"|>;
jpsi = QSMesonMass[al1, "c", "c", 0, 1, 0];
two = QSRun[<|"task" -> "spectrum", "model" -> al1, "particles" -> {"c", "c~"},
    "L_max" -> 1, "levels" -> 1|>];
ok = StringQ[QSVersion[]] && Abs[jpsi - 3.101] < 1.5*^-3 && Length[two["states"]] == 4 &&
   Quiet[QSRun[<|"task" -> "nothing"|>]] === $Failed;
Print["binding_wolfram ", If[ok, "ok ", "FAILED "], QSVersion[], "  J/psi ", jpsi];
If[! ok, Exit[1]];
