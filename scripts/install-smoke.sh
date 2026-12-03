#!/usr/bin/env bash
# Install a finished build into a temporary prefix and use it as a stranger
# would: the command line, a fit with the installed state files, the CMake and
# pkg-config packages from C, and the Python binding.
#   scripts/install-smoke.sh [build-directory]
set -euo pipefail
repo=$(cd "$(dirname "$0")/.." && pwd)
build=$(cd "${1:-$repo/build/release}" && pwd)
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
prefix=$tmp/prefix
cmake --install "$build" --prefix "$prefix" >/dev/null
share=$prefix/share/quarkonium-system
libdir=$(dirname "$(find "$prefix" -name libqs.so | head -1)")
unset QS_LIBRARY QS_ROOT

cd "$tmp"
"$prefix/bin/qs" version
# QS_ROOT forces the installed state files although the source tree is there
QS_ROOT=$share "$prefix/bin/qs" fit --pdg "$share/data/pdg-subset.sqlite" --systems ccbar >fit.txt
grep -m1 'theory floor' fit.txt

cmake -S "$repo/examples/consumer" -B consumer -DCMAKE_PREFIX_PATH="$prefix" >/dev/null
cmake --build consumer >/dev/null
consumer/jpsi

if command -v pkg-config >/dev/null; then
  # shellcheck disable=SC2046
  cc "$repo/examples/consumer/jpsi.c" -o jpsi-pc \
    $(PKG_CONFIG_PATH="$libdir/pkgconfig" pkg-config --cflags --libs qs) -lm
  LD_LIBRARY_PATH=$libdir ./jpsi-pc
fi

if command -v python3 >/dev/null; then
  PYTHONPATH=$share/python python3 -B -c \
    'import qs; print("python", qs.version(), round(qs.meson_mass({"family": "AL1"}, "c", "c", S=1), 4))'
fi
echo "install-smoke: ok"
