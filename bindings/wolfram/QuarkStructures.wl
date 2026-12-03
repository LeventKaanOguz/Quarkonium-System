(* ::Package:: *)
(* QuarkStructures from the Wolfram Language (13.3 or newer): libqs through
   ForeignFunctionLoad (src/capi/qs.h). Requests and results are the objects of
   docs/API.md as associations; there is no physics in this file.

     Get["bindings/wolfram/QuarkStructures.wl"];
     QSRun[<|"task" -> "spectrum", "model" -> <|"family" -> "AL1"|>,
             "particles" -> {"c", "c~"}|>]

   The library is Environment["QS_LIBRARY"], else build/release/libqs.so of
   this repository, else the one of the installation this file belongs to. *)

BeginPackage["QuarkStructures`"];

QSVersion::usage = "QSVersion[] gives the version of the engine.";
QSRequest::usage = "QSRequest[assoc] runs a request and gives the whole answer.";
QSRun::usage = "QSRun[assoc] runs a request and gives its result.";
QSMesonMass::usage = "QSMesonMass[model, quark, antiquark, L, S, n] gives the mass in GeV of level n of the partial wave (L, S), J = L + S.";
QSRun::failed = "The engine refused the request: `1`";

Begin["`Private`"];

$source = $InputFileName;

(* in the repository, or installed in <prefix>/share/quarkonium-system/wolfram *)
library[] := library[] = Module[{env = Environment["QS_LIBRARY"], places},
  places = {FileNameJoin[{DirectoryName[$source, 3], "build", "release", "libqs.so"}],
    FileNameJoin[{DirectoryName[$source, 4], "lib", "libqs.so"}],
    FileNameJoin[{DirectoryName[$source, 4], "lib64", "libqs.so"}]};
  If[StringQ[env], env, SelectFirst[places, FileExistsQ, "libqs.so"]]];

byte = "RawPointer"::["UnsignedInteger8"];

load[name_, type_] := load[name, type] = ForeignFunctionLoad[library[], name, type];

QSVersion[] := RawMemoryImport[load["qs_version", {} -> byte][], "String"];

QSRequest[req_Association] := Module[{in, out, text},
  in = RawMemoryExport[ExportString[req, "RawJSON", "Compact" -> True], "String"];
  out = load["qs_run", {byte} -> byte][in];
  text = RawMemoryImport[out, "String"];
  load["qs_free", {byte} -> "Void"][out];
  ImportString[text, "RawJSON"]];

QSRun[req_Association] := With[{answer = QSRequest[req]},
  If[TrueQ[answer["ok"]], answer["result"],
    Message[QSRun::failed, answer["error"]]; $Failed]];

QSMesonMass[model_Association, quark_String, antiquark_String,
    L_Integer : 0, S_Integer : 0, n_Integer : 0] :=
  With[{r = QSRun[<|"task" -> "spectrum", "model" -> model,
          "particles" -> {quark, antiquark <> "~"}, "L_max" -> L, "levels" -> n + 1|>]},
    If[r === $Failed, $Failed,
      SelectFirst[r["states"],
        #["L"] == L && #["S"] == S && #["J"] == L + S && #["n"] == n &,
        <|"mass_GeV" -> Missing["NoSuchState"]|>]["mass_GeV"]]];

End[];
EndPackage[];
