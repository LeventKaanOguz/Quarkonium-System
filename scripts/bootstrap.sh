#!/usr/bin/env bash
# Build QuarkStructures on a machine without admin rights (e.g. Ubuntu 22.04 on a
# group server) or with the system toolchain if it is recent enough.
#
#   scripts/bootstrap.sh            # toolchain (if needed) + Release build + fast tests
#   QS_PREFIX=/scratch/me/qs scripts/bootstrap.sh   # put the toolchain elsewhere
#
# Needs: bash, curl, tar, and ~2 GB in $QS_PREFIX (default ~/.qs). Uses micromamba
# from GitHub and packages from conda-forge; nothing is installed system-wide.
set -euo pipefail
cd "$(dirname "$0")/.."
PREFIX=${QS_PREFIX:-$HOME/.qs}
ENV=qs

have_system_toolchain() {
  command -v cmake >/dev/null && command -v ninja >/dev/null && command -v g++ >/dev/null || return 1
  local gv; gv=$(g++ -dumpfullversion | cut -d. -f1)
  [ "$gv" -ge 14 ] || return 1
  printf '#include <Eigen/Dense>\n#include <gtest/gtest.h>\n#include <sqlite3.h>\nint main(){}\n' |
    g++ -std=c++23 -I/usr/include/eigen3 -x c++ - -o /dev/null 2>/dev/null
}

if [ "${QS_FORCE_MAMBA:-0}" != 1 ] && have_system_toolchain; then
  echo "bootstrap: using the system toolchain ($(g++ -dumpfullversion), $(cmake --version | head -1))"
  RUN=()
  unset MAMBA_ROOT_PREFIX
else
  mkdir -p "$PREFIX/bin"
  if [ ! -x "$PREFIX/bin/micromamba" ]; then
    echo "bootstrap: fetching micromamba into $PREFIX/bin"
    curl -fsSL -o "$PREFIX/bin/micromamba" \
      https://github.com/mamba-org/micromamba-releases/releases/latest/download/micromamba-linux-64
    chmod +x "$PREFIX/bin/micromamba"
  fi
  export MAMBA_ROOT_PREFIX="$PREFIX/mamba"
  MM="$PREFIX/bin/micromamba"
  if ! "$MM" env list | grep -q "^ *$ENV "; then
    echo "bootstrap: creating the conda-forge environment '$ENV' (compilers, cmake, ninja, eigen, gtest, sqlite, python)"
    "$MM" create -y -q -n "$ENV" -c conda-forge \
      "gxx_linux-64>=14" cmake ninja eigen gtest sqlite python=3.12 numpy scipy
  fi
  RUN=("$MM" run -n "$ENV")
fi

"${RUN[@]}" cmake --preset release -DQGEM_WITH_ROOT=OFF >/dev/null
"${RUN[@]}" cmake --build --preset release -j "$(nproc)"
"${RUN[@]}" ctest --preset release -j "$(nproc)" --output-on-failure | tail -3

[ -f data/pdg-2026.0.sqlite ] ||
  echo "bootstrap: data/pdg-2026.0.sqlite is missing; copy it from your laptop (the fits need it; the tests do not)."
{ echo "#!/usr/bin/env bash"
  [ -n "${MAMBA_ROOT_PREFIX:-}" ] && printf 'export MAMBA_ROOT_PREFIX=%q\n' "$MAMBA_ROOT_PREFIX"
  printf 'exec'; printf ' %q' "${RUN[@]}"; echo ' "$@"'; } > scripts/env.sh
chmod +x scripts/env.sh
echo "bootstrap: done. Run any command in the toolchain with scripts/env.sh <command>."
