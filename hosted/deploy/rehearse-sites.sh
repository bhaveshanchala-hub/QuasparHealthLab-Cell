#!/bin/sh
# Rehearsal of the four-name layout on this machine only: the website, the Studio, the status address and
# the documentation behind one TLS proxy, with production settings, no sign-in and freshly generated secrets.
#
#   helioslab.localhost   app.helioslab.localhost   api.helioslab.localhost   docs.helioslab.localhost
#
# The proxy issues itself private certificates for these names and the check looks them up as 127.0.0.1
# inside its own process, so nothing here needs a DNS record or reaches the public internet. Passing this
# is not evidence that helioslab.bio works: it shows that the files in this directory route four names
# correctly.
#
#   sh hosted/deploy/rehearse-sites.sh            build if needed, start, check, stop and remove
#   KEEP=1 sh hosted/deploy/rehearse-sites.sh     leave it running for a look in a browser
#   sh hosted/deploy/rehearse-sites.sh down       stop and remove a kept rehearsal
#
# Needs Docker with the compose plugin, ports 80 and 443 free, and Python 3.12 with NumPy and httpx.
set -eu
here=$(cd "$(dirname "$0")" && pwd)
root=$(cd "$here/../.." && pwd)
py=${PYTHON:-python3}
name=${HELIOS_REHEARSAL_NAME:-helioslab.localhost}
work=${HELIOS_REHEARSAL_DIR:-${TMPDIR:-/tmp}/helios-sites-rehearsal}
compose() { (cd "$here" && HELIOS_SITE_DIR="$work/site" docker compose -p helios-sites-rehearsal \
  --env-file "$work/production.env" -f compose.yml -f compose.sites.yml --profile edge --profile ops "$@"); }
if [ "${1:-up}" = "down" ]; then compose down -v; rm -rf "$work"; exit 0; fi
commit=$(git -C "$root" rev-parse --short=12 HEAD)
if ! docker image inspect "helios-hosted:$commit" >/dev/null 2>&1; then
  context=$(mktemp -d)
  "$py" "$root/hosted/deploy/build_context.py" "$context/ctx" ${HELIOS_EXTRA_CA:+--extra-ca "$HELIOS_EXTRA_CA"}
  # shellcheck disable=SC2086
  docker build ${HELIOS_BUILD_ARGS:-} -t "helios-hosted:$commit" "$context/ctx"
  rm -rf "$context"
fi
rm -rf "$work" && mkdir -p "$work" && chmod 700 "$work"
"$py" "$here/new_env.py" --site-domain "$name" --operator "Local rehearsal, not a public deployment" \
  --contact rehearsal@example.org --image "helios-hosted:$commit" --out "$work/production.env"
"$py" "$root/website/build.py" --out "$work/site" --site-url "https://$name" --app-url "https://app.$name" \
  --docs-url "https://docs.$name" --contact rehearsal@example.org >/dev/null
chmod -R a+rX "$work/site" && chmod a+x "$work"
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
  (cd "$root" && "$py" -m hosted.deploy.smoke --sites "$name" --ca "$work/root.crt" --resolve-to 127.0.0.1) || status=$?
fi
if [ "${KEEP:-}" = 1 ] && [ "$status" = 0 ]; then
  echo "Left running: https://$name  https://app.$name  https://api.$name/readyz  https://docs.$name"
  echo "Private certificate: $work/root.crt. Remove with: sh hosted/deploy/rehearse-sites.sh down"
else
  compose down -v; rm -rf "$work"
fi
exit "$status"
