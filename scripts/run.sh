#!/usr/bin/env bash
# Start a long job in the background so that it survives logout, with a log.
#
#   scripts/run.sh sweep main                  # build/release/qs sweep main --jobs <cores>
#   scripts/run.sh multiquark                  # build/release/qs multiquark --jobs <cores>
#   scripts/run.sh cmd <any command...>        # anything else, in the toolchain
#   QS_JOBS=8 scripts/run.sh sweep main        # limit the cores (default: all)
#
# Every job resumes where it stopped (one JSON per finished run under results/), so
# a killed job is restarted with the same command. Logs: logs/<name>-<date>.log;
# follow with `tail -f`, list with `ls -t logs | head`.
set -euo pipefail
cd "$(dirname "$0")/.."
[ -x scripts/env.sh ] || { echo "run: first run scripts/bootstrap.sh"; exit 1; }
JOBS=${QS_JOBS:-$(nproc)}
what=${1:?usage: scripts/run.sh sweep|multiquark|al1|cmd ...}; shift
case "$what" in
  sweep)      cmd=(build/release/qs sweep "$@" --jobs "$JOBS"); name="sweep-${1:-all}" ;;
  multiquark) cmd=(build/release/qs multiquark --jobs "$JOBS" "$@"); name=multiquark ;;
  al1)        cmd=(build/release/qs al1 --jobs "$JOBS" "$@"); name=al1 ;;
  cmd)        cmd=("$@"); name=$(basename "$1") ;;
  *) echo "run: unknown job '$what'"; exit 1 ;;
esac
mkdir -p logs
log="logs/$name-$(date +%Y%m%d-%H%M%S).log"
{ echo "# host $(hostname), $(nproc) cores, $JOBS jobs, commit $(git rev-parse --short HEAD 2>/dev/null || echo ?)"
  echo "# ${cmd[*]}"; } > "$log"
nohup scripts/env.sh "${cmd[@]}" >> "$log" 2>&1 &
echo "run: started pid $! -> $log"
