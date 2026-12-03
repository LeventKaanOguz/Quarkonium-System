# The Julia binding against the engine (ctest: binding_julia).
include(joinpath(@__DIR__, "QuarkStructures.jl"))
using .QuarkStructures
using Test

al1 = Dict("family" => "AL1")
jpsi = meson_mass(al1, 'c', 'c'; L=0, S=1)
@test abs(jpsi - 3.101) < 1.5e-3
two = QuarkStructures.run(Dict("task" => "spectrum", "model" => al1,
                               "particles" => ["c", "c~"], "L_max" => 1, "levels" => 1))
@test length(two["states"]) == 4
n = system_masses(Dict("model" => al1, "particles" => ["c", "c~"], "S" => 1,
                       "basis" => Dict("n" => 20, "r1" => 0.03, "rmax" => 25)); levels=2)
@test length(n) == 2 && abs(n[1] - jpsi) < 2e-5
@test potential(al1, 'c', 'c', 1, 100.0) ≈ 0.1653 * 100 - 0.5069 / 100 - 0.8321
@test_throws QSError QuarkStructures.run(Dict("task" => "nothing"))
@test_throws QSError meson_mass(al1, 'x', 'c')
println("binding_julia ok ", version())
