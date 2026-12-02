#!/usr/bin/env bash
# Start a long job in the background so that it survives logout, with a log.
#
#   scripts/run.sh sweep main apriori          # python3 analysis/sweep.py main apriori -j <cores>
#   scripts/run.sh multiquark                  # python3 analysis/multiquark.py -j <cores>
#   scripts/run.sh cmd <any command...>        # anything else, in the toolchain
#   QS_JOBS=8 scripts/run.sh sweep main        # limit the cores (default: all)
#
# Every script resumes where it stopped (one JSON per finished run under results/), so
# a killed job is restarted with the same command. Logs: logs/<name>-<date>.log;
# follow with `tail -f`, list with `ls -t logs | head`.
set -euo pipefail
cd "$(dirname "$0")/.."
[ -x scripts/env.sh ] || { echo "run: first run scripts/bootstrap.sh"; exit 1; }
JOBS=${QS_JOBS:-$(nproc)}
what=${1:?usage: scripts/run.sh sweep|multiquark|al1|cmd ...}; shift
case "$what" in
  sweep)      cmd=(python3 analysis/sweep.py "$@" -j "$JOBS"); name="sweep-${1:-all}" ;;
  multiquark) cmd=(python3 analysis/multiquark.py -j "$JOBS" "$@"); name=multiquark ;;
  al1)        cmd=(python3 analysis/al1_light.py -j "$JOBS" "$@"); name=al1 ;;
  cmd)        cmd=("$@"); name=$(basename "$1") ;;
  *) echo "run: unknown job '$what'"; exit 1 ;;
esac
mkdir -p logs
log="logs/$name-$(date +%Y%m%d-%H%M%S).log"
{ echo "# host $(hostname), $(nproc) cores, $JOBS jobs, commit $(git rev-parse --short HEAD 2>/dev/null || echo ?)"
  echo "# ${cmd[*]}"; } > "$log"
nohup scripts/env.sh "${cmd[@]}" >> "$log" 2>&1 &
echo "run: started pid $! -> $log"
