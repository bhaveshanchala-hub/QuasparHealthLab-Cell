#!/usr/bin/env bash
# Double-click in Finder to open Studio, or run from Terminal with a participant ID.
exec bash "$(dirname "${BASH_SOURCE[0]}")/launch.sh" "$@"
