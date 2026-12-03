# Other languages

The engine is a C++ library with a small C interface, `libqs`. Every binding sends the same
[JSON requests](../API.md) through it; none contains physics.

All examples compute the \(J/\psi\) in the AL1 potential, 3.1013 GeV.

=== "Command line"

    ```bash
    echo '{"task":"spectrum","model":{"family":"AL1"},"particles":["c","c~"],"L_max":0,"levels":1}' \
      | build/release/qs run -
    ```

=== "C++"

    Link the CMake target `qgem` and call the engine directly (`bindings/cpp/example.cpp`):

    ```cpp
    #include <iostream>
    #include "api/engine.hpp"

    int main() {
      const auto out = qgem::api::run(qgem::api::Value::parse(
          R"({"task":"spectrum","model":{"family":"AL1"},"particles":["c","c~"],
              "L_max":0,"levels":2})"));
      for (const auto& s : out.at("result").at("states").items())
        std::cout << s.at("state").str() << " n=" << s.at("n").integer() << "  "
                  << 1000 * s.at("mass_GeV").number() << " MeV\n";
    }
    ```

    ```bash
    $ build/release/qs_example_cpp
    1S0 n=0  3005.25 MeV
    1S0 n=1  3608.23 MeV
    3S1 n=0  3101.26 MeV
    3S1 n=1  3641.15 MeV
    ```

=== "Python"

    ```python
    # PYTHONPATH=bindings/python
    import qs

    qs.version()                                          # '2.2.0'
    qs.meson_mass({"family": "AL1"}, "c", "c", S=1)       # 3.10125...  (GeV)
    qs.potential({"family": "AL1"}, "c", "c", 1, 2.0)     # -0.7448...  (GeV at r = 2 /GeV)
    r = qs.run(task="spectrum", model={"family": "AL1"}, particles=["c", "c~"])
    qs.system_masses(model={"family": "AL1"}, particles=["c", "c", "c"], S=1.5, levels=2)
    ```

    Standard library only (`ctypes`). A refused request raises `qs.QSError`.

=== "Julia"

    ```julia
    include("bindings/julia/QuarkStructures.jl"); using .QuarkStructures
    al1 = Dict("family" => "AL1")
    meson_mass(al1, 'c', 'c'; S=1)
    r = QuarkStructures.run(Dict("task" => "spectrum", "model" => al1,
                                 "particles" => ["c", "c~"]))
    system_masses(Dict("model" => al1, "particles" => ["c","c","c"], "S" => 1.5); levels=2)
    ```

    No packages needed.

=== "Wolfram"

    ```wolfram
    Get["bindings/wolfram/QuarkStructures.wl"];
    al1 = <|"family" -> "AL1"|>;
    QSMesonMass[al1, "c", "c", 0, 1, 0]      (* model, quark, antiquark, L, S, n *)
    QSRun[<|"task" -> "spectrum", "model" -> al1, "particles" -> {"c", "c~"}|>]
    ```

    Needs version 13.3 or newer (`ForeignFunctionLoad`).

=== "C"

    ```c
    #include <stdio.h>
    #include "qs.h"

    int main(void) {
      double m = qs_meson_mass("{\"family\":\"AL1\"}", 'c', 'c', 0, 1, 0);
      printf("%s: %.4f GeV\n", qs_version(), m);
      return 0;
    }
    ```

    ```bash
    cc -I src/capi example.c -L build/release -lqs -Wl,-rpath,$PWD/build/release -o example
    ```

The bindings look for `build/release/libqs.so`, or, when [installed](../getting-started.md#installing), for the library
of their installation (`share/quarkonium-system/python` and so on); set `QS_LIBRARY` to use another one.
