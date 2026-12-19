#!/bin/sh
# Rehearsal of the first public start, on this machine only: the production configuration with no sign-in
# (the public demonstration and nothing else), behind the TLS proxy, with freshly generated secrets.
# The proxy issues itself a private certificate for "localhost"; nothing here is on the public internet,
# and passing this is not evidence that a real address works.
#
#   sh hosted/deploy/rehearse-public.sh            build if needed, start, check, stop and remove
#   KEEP=1 sh hosted/deploy/rehearse-public.sh     leave it running at https://localhost for a look
#   sh hosted/deploy/rehearse-public.sh down       stop and remove a kept rehearsal
#
# Needs Docker with the compose plugin, ports 80 and 443 free, and Python 3.12 with NumPy and httpx.
set -eu
here=$(cd "$(dirname "$0")" && pwd)
root=$(cd "$here/../.." && pwd)
py=${PYTHON:-python3}
work=${HELIOS_REHEARSAL_DIR:-${TMPDIR:-/tmp}/helios-public-rehearsal}
compose() { (cd "$here" && docker compose -p helios-rehearsal --env-file "$work/production.env" --profile edge --profile ops "$@"); }
if [ "${1:-up}" = "down" ]; then compose down -v; rm -rf "$work"; exit 0; fi
commit=$(git -C "$root" rev-parse --short=12 HEAD)
if ! docker image inspect "helios-hosted:$commit" >/dev/null 2>&1; then
  context=$(mktemp -d)
  "$py" "$root/hosted/deploy/build_context.py" "$context/ctx" ${HELIOS_EXTRA_CA:+--extra-ca "$HELIOS_EXTRA_CA"}
  # shellcheck disable=SC2086
  docker build ${HELIOS_BUILD_ARGS:-} -t "helios-hosted:$commit" "$context/ctx"
  rm -rf "$context"
fi
mkdir -p "$work" && chmod 700 "$work"
secret() { "$py" -c "import secrets; print(secrets.token_urlsafe(48))"; }
umask 077
cat > "$work/production.env" <<ENV
HELIOS_ENV=production
HELIOS_DOMAIN=localhost
HELIOS_BASE_URL=https://localhost
HELIOS_IMAGE=helios-hosted:$commit
HELIOS_SECRET_KEY=$(secret)
POSTGRES_PASSWORD=$(secret)
HELIOS_OWNER_PASSWORD=$(secret)
HELIOS_APP_PASSWORD=$(secret)
HELIOS_WORKER_PASSWORD=$(secret)
HELIOS_OPERATOR_PASSWORD=$(secret)
HELIOS_CONTACT_EMAIL=rehearsal@example.org
HELIOS_OPERATOR_NAME=Local rehearsal, not a public deployment
HELIOS_GATE_PUBLIC_DEMO=on
HELIOS_GATE_REAL_DATA=off
HELIOS_GATE_CONTRIBUTIONS=off
HELIOS_GATE_MODEL_PROMOTION=off
ENV
status=0
compose run --rm ops python -m hosted.cli check-config
compose up -d --wait db app worker edge
# The proxy's own certificate authority, so the check verifies TLS instead of switching verification off.
tries=0
until compose exec -T edge cat /data/caddy/pki/authorities/local/root.crt > "$work/root.crt" 2>/dev/null && [ -s "$work/root.crt" ]; do
  tries=$((tries + 1)); [ "$tries" -lt 30 ] || { echo "the proxy produced no certificate"; status=1; break; }
  sleep 1
done
if [ "$status" = 0 ]; then
  (cd "$root" && "$py" -m hosted.deploy.smoke --public https://localhost --ca "$work/root.crt") || status=$?
fi
if [ "${KEEP:-}" = 1 ] && [ "$status" = 0 ]; then
  echo "Left running at https://localhost (private certificate: $work/root.crt). Remove with: sh hosted/deploy/rehearse-public.sh down"
else
  compose down -v; rm -rf "$work"
fi
exit "$status"
