#!/usr/bin/env bash
# QHL pilot launcher — macOS / Linux.
#
# Creates a NumPy-only Python 3.12 virtual environment (once), then starts the
# local vaccine-cases page on 127.0.0.1. Everything stays on this machine.
#
# Usage:   ./pilot/launch.sh [PARTICIPANT_ID] [PORT]
#   PARTICIPANT_ID   a short code for this person's private work folder (default P1)
#   PORT             the local port to serve on (default 8787)
#
# The coordinator runs this with a fresh PARTICIPANT_ID for each participant so
# their cases never mix. Stop the server with Ctrl-C.
set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"   # package/repo root (pilot/ is one level down)
cd "$HERE"

PARTICIPANT="${1:-P1}"
PORT="${2:-8787}"

# Find a Python that is exactly 3.12.
PY=""
for c in python3.12 python3 python; do
  if command -v "$c" >/dev/null 2>&1 \
     && "$c" -c 'import sys; raise SystemExit(0 if sys.version_info[:2]==(3,12) else 1)' >/dev/null 2>&1; then
    PY="$c"; break
  fi
done
if [ -z "$PY" ]; then
  echo "QHL needs Python 3.12. Install it from https://www.python.org/downloads/ and run this again." >&2
  exit 1
fi

# One NumPy-only virtual environment, created on first run and reused afterwards.
if [ ! -d .venv ]; then
  echo "Creating the Python environment (first run only)…"
  "$PY" -m venv .venv
fi
./.venv/bin/python -m pip install --upgrade pip >/dev/null
./.venv/bin/python -m pip install numpy==1.26.4 >/dev/null

WORK="$HOME/qhl-pilot/$PARTICIPANT"
mkdir -p "$WORK"
URL="http://127.0.0.1:$PORT/vaccine-cases"

echo
echo "QHL is starting at:  $URL"
echo "Private case files:  $WORK   (outside the project; delete to reset)"
echo "Stop the server with Ctrl-C."
echo

# Open the page once the server is up (best effort; ignore if no opener).
( sleep 2
  if command -v open     >/dev/null 2>&1; then open "$URL"
  elif command -v xdg-open >/dev/null 2>&1; then xdg-open "$URL"
  fi ) >/dev/null 2>&1 &

exec ./.venv/bin/python src/workspace.py --work-dir "$WORK" serve --port "$PORT"
