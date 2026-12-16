#!/usr/bin/env bash
# QHL pilot launcher for macOS — double-click this file in Finder.
# It just runs pilot/launch.sh next to it. Pass a participant id / port by
# running launch.sh from Terminal instead (see the installation guide).
exec "$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/launch.sh" "$@"
