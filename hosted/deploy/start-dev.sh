#!/bin/sh
# One command: build the image from the committed files and start Helios on this machine with the
# development sign-in fixture, on http://127.0.0.1:8080. Nothing is reachable from other machines.
#
#   sh hosted/deploy/start-dev.sh          start (builds on first use or after a new commit)
#   sh hosted/deploy/start-dev.sh down     stop and remove the containers and their data
#
# Needs Docker with the compose plugin, and Python 3.12 with NumPy (only to check the build context).
set -eu
here=$(cd "$(dirname "$0")" && pwd)
root=$(cd "$here/../.." && pwd)
compose() { (cd "$here" && docker compose --env-file dev.env -f compose.yml -f compose.dev.yml "$@"); }
[ -f "$here/dev.env" ] || cp "$here/dev.env.example" "$here/dev.env"
if [ "${1:-up}" = "down" ]; then compose --profile ops down -v; exit 0; fi
commit=$(git -C "$root" rev-parse --short=12 HEAD)
if ! docker image inspect "helios-hosted:$commit" >/dev/null 2>&1; then
  context=$(mktemp -d)
  trap 'rm -rf "$context"' EXIT
  # Behind an inspecting proxy: HELIOS_EXTRA_CA=/path/to/ca.crt and HELIOS_BUILD_ARGS="--build-arg APT_HTTPS=1 ...".
  "${PYTHON:-python3}" "$root/hosted/deploy/build_context.py" "$context/ctx" ${HELIOS_EXTRA_CA:+--extra-ca "$HELIOS_EXTRA_CA"}
  # shellcheck disable=SC2086
  docker build ${HELIOS_BUILD_ARGS:-} -t "helios-hosted:$commit" -t helios-hosted:local "$context/ctx"
fi
HELIOS_IMAGE="helios-hosted:$commit" compose up -d --wait
echo "Helios is running at http://127.0.0.1:$(grep '^HELIOS_DEV_PORT=' "$here/dev.env" | cut -d= -f2)"
echo "Check it end to end:  python -m hosted.deploy.smoke http://127.0.0.1:8080"
