#!/usr/bin/env bash
# The section of CHANGELOG.md for one version, as release notes.
#   scripts/release-notes.sh 2.2.0
set -euo pipefail
version=${1:?usage: scripts/release-notes.sh X.Y.Z}
notes=$(awk -v head="## [$version]" '
  index($0, head) == 1 { inside = 1; next }
  /^## \[/ { inside = 0 }
  inside' "$(dirname "$0")/../CHANGELOG.md")
[ -n "$notes" ] || { echo "release-notes: no section for $version in CHANGELOG.md" >&2; exit 1; }
printf '%s\n' "$notes"
