"""The Python binding against the engine (ctest: binding_python)."""
import qs

al1 = {"family": "AL1"}
assert qs.version().count(".") == 2
jpsi = qs.meson_mass(al1, "c", "c", L=0, S=1)
assert abs(jpsi - 3.101) < 1.5e-3, jpsi
two = qs.run(task="spectrum", model=al1, particles=["c", "c~"], L_max=1, levels=1)
assert len(two["states"]) == 4
n = qs.system_masses(model=al1, particles=["c", "c~"], S=1, levels=2,
                     basis={"n": 20, "r1": 0.03, "rmax": 25})
assert len(n) == 2 and abs(n[0] - jpsi) < 2e-5, n
far = qs.potential(al1, "c", "c", 1, 100.0)
assert abs(far - (0.1653 * 100 - 0.5069 / 100 - 0.8321)) < 1e-12
for call in (lambda: qs.run(task="nothing"), lambda: qs.meson_mass(al1, "x", "c")):
    try:
        call()
    except qs.QSError:
        pass
    else:
        raise AssertionError("an invalid request was accepted")
# a result carries its request: replaying it gives the same numbers
first = qs.request({"task": "spectrum", "model": al1, "particles": ["b", "c~"], "L_max": 0})
again = qs.request(first["request"])
assert first == again
print("binding_python ok", qs.version())
