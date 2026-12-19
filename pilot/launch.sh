#!/usr/bin/env bash
# ./pilot/launch.sh [WORKSPACE] [PORT] defaults to Studio on port 8787.
# launch_studio.py installs numpy==1.26.4 once, then uses workspace.py to serve locally.
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")/.."
for py in python3.12 python3 python; do
  if "$py" -I -c 'import sys; sys.exit(sys.version_info[:2] != (3, 12))' >/dev/null 2>&1; then
    exec "$py" -I pilot/launch_studio.py "$@"
  fi
done
echo "Helios needs Python 3.12. Install it from https://www.python.org/downloads/ and try again." >&2
exit 1
