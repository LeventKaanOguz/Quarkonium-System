"""QuarkStructures from Python: a ctypes wrapper of libqs (src/capi/qs.h).

    import qs
    r = qs.run(task="spectrum", model={"family": "AL1"}, particles=["c", "c~"])
    qs.meson_mass({"family": "AL1"}, "c", "c", L=0, S=1, n=0)

The library is taken from $QS_LIBRARY, else from build/release of this
repository, else from the installation this file belongs to, else from the
system search path. Requests and results are the
objects of docs/API.md; there is no physics in this file. Standard library only.
"""
import ctypes
import json
import math
import os
from pathlib import Path

__all__ = ["QSError", "version", "run", "request", "potential", "meson_mass", "system_masses"]


class QSError(RuntimeError):
    """The engine refused a request."""


def _load():
    path = os.environ.get("QS_LIBRARY")
    if not path:
        here = Path(__file__).resolve()
        # in the repository; installed in <prefix>/share/quarkonium-system/python
        places = [here.parents[2] / "build" / "release"]
        places += [here.parents[3] / lib for lib in ("lib", "lib64")] if len(here.parents) > 3 else []
        found = [p / "libqs.so" for p in places if (p / "libqs.so").exists()]
        path = str(found[0]) if found else "libqs.so"
    lib = ctypes.CDLL(path)
    lib.qs_version.restype = ctypes.c_char_p
    lib.qs_run.argtypes = [ctypes.c_char_p]
    lib.qs_run.restype = ctypes.c_void_p
    lib.qs_free.argtypes = [ctypes.c_void_p]
    lib.qs_last_error.restype = ctypes.c_char_p
    lib.qs_potential.argtypes = [ctypes.c_char_p, ctypes.c_char, ctypes.c_char,
                                 ctypes.c_int, ctypes.c_double]
    lib.qs_potential.restype = ctypes.c_double
    lib.qs_meson_mass.argtypes = [ctypes.c_char_p, ctypes.c_char, ctypes.c_char,
                                  ctypes.c_int, ctypes.c_int, ctypes.c_int]
    lib.qs_meson_mass.restype = ctypes.c_double
    lib.qs_system_masses.argtypes = [ctypes.c_char_p, ctypes.POINTER(ctypes.c_double),
                                     ctypes.c_int]
    lib.qs_system_masses.restype = ctypes.c_int
    return lib


_lib = _load()


def version():
    return _lib.qs_version().decode()


def request(obj):
    """Run a request object; return the whole answer (ok, version, request, result)."""
    pointer = _lib.qs_run(json.dumps(obj, allow_nan=False).encode())
    if not pointer:
        raise MemoryError("qs_run")
    try:
        answer = json.loads(ctypes.string_at(pointer).decode())
    finally:
        _lib.qs_free(pointer)
    if not answer["ok"]:
        raise QSError(answer["error"])
    return answer


def run(**fields):
    """run(task=..., ...) -> the result object."""
    return request(fields)["result"]


def _failed():
    raise QSError(_lib.qs_last_error().decode())


def potential(model, quark, antiquark, S, r):
    """Colour-singlet quark-antiquark potential at r (GeV^-1), GeV."""
    v = _lib.qs_potential(json.dumps(model).encode(), quark.encode(), antiquark.encode(), S, r)
    return _failed() if math.isnan(v) else v


def meson_mass(model, quark, antiquark, L=0, S=0, n=0):
    """Mass (GeV) of level n of the partial wave (L, S), J = L + S."""
    v = _lib.qs_meson_mass(json.dumps(model).encode(), quark.encode(), antiquark.encode(), L, S, n)
    return _failed() if math.isnan(v) else v


def system_masses(levels=4, **fields):
    """Level masses (GeV) of an N = 2..5 system request."""
    fields = dict(fields, task="system", levels=levels)
    buffer = (ctypes.c_double * levels)()
    n = _lib.qs_system_masses(json.dumps(fields).encode(), buffer, levels)
    return _failed() if n < 0 else list(buffer[:n])
