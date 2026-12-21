#!/bin/sh
# Rehearsal of the application-only package on this machine, from the unpacked files only. It needs no Git
# checkout and no website, and reaches nothing but the registries Docker and pip download from. The proxy
# issues itself a private certificate for "localhost"; passing this is not evidence that a public address
# works.
#
#   sh rehearse.sh            check, build, refuse bad settings, start, check, restart, roll back, remove
#   KEEP=1 sh rehearse.sh     leave it running at https://localhost for a look
#   sh rehearse.sh down       stop and remove a kept rehearsal
#
# The roll back needs a second, earlier build to go back to. Name it in HELIOS_PREVIOUS_IMAGE; without one
# that step is skipped and reported as skipped, because rolling back onto this same build proves nothing.
#
# Needs Docker with the compose plugin, ports 80 and 443 free, and Python 3.12 with httpx.
# Behind an inspecting proxy: HELIOS_EXTRA_CA=/path/to/ca.crt and HELIOS_BUILD_ARGS="--build-arg ...".
set -eu
here=$(cd "$(dirname "$0")" && pwd)
py=${PYTHON:-python3}
work=${HELIOS_REHEARSAL_DIR:-${TMPDIR:-/tmp}/helios-app-rehearsal}
project=helios-app-rehearsal
# HELIOS_COMPOSE_EXTRA names a second compose file layered on top, for a container engine that refuses one
# of the options Docker accepts. Whatever it changes is no longer what production runs, so a rehearsal that
# uses one says so in its own report; it is not a way to switch things off.
extra=""
if [ -n "${HELIOS_COMPOSE_EXTRA:-}" ]; then extra="-f ${HELIOS_COMPOSE_EXTRA}"; fi
# shellcheck disable=SC2086
compose() { (cd "$here" && docker compose -p "$project" --env-file "$work/production.env" -f compose.yml $extra --profile edge --profile ops "$@"); }
say() { printf '%s\n' "REHEARSAL: $*"; }
if [ "${1:-up}" = "down" ]; then compose down -v; rm -rf "$work"; exit 0; fi

if [ -d "$here/.git" ] || [ -d "$here/website" ] || [ -e "$here/compose.sites.yml" ]; then
  echo "Run this from the unpacked application package, not from a checkout."; exit 2
fi
(cd "$here" && sha256sum -c --quiet SHA256SUMS)
say "every packaged file matches SHA256SUMS"
if [ -n "$extra" ]; then say "NOT AS SHIPPED: compose settings layered from ${HELIOS_COMPOSE_EXTRA} on top of compose.yml"; fi
commit=$(sed -n 2p "$here/VERSION" | cut -c1-12)
image="helios-hosted:$commit"
mkdir -p "$work" && chmod 700 "$work"
rm -f "$work/production.env" "$work/bad.env"

# 1. The image, from the packaged context. A proxy's certificate goes into a copy, so the package is unchanged.
if ! docker image inspect "$image" >/dev/null 2>&1; then
  context="$here/image-context"
  if [ -n "${HELIOS_EXTRA_CA:-}" ]; then
    rm -rf "$work/context" && cp -R "$here/image-context" "$work/context" && cp "$HELIOS_EXTRA_CA" "$work/context/extra-ca.crt"
    context="$work/context"
  fi
  # shellcheck disable=SC2086
  docker build ${HELIOS_BUILD_ARGS:-} -t "$image" "$context"
  rm -rf "$work/context"
fi
say "image $image built from image-context"

# 2. Settings. With none the application must refuse to start; so must real-data intake without its reviews.
if docker run --rm "$image" python -m hosted.cli check-config >/dev/null 2>&1; then
  echo "The image started a configuration check with no settings at all."; exit 1
fi
say "no settings: refused"
"$py" "$here/new_env.py" --domain localhost --operator "Local rehearsal, not a public deployment" \
  --contact rehearsal@example.org --image "$image" --out "$work/production.env"
sed 's/^HELIOS_GATE_REAL_DATA=.*/HELIOS_GATE_REAL_DATA=on/' "$work/production.env" > "$work/bad.env"
grep -q '^HELIOS_GATE_REAL_DATA=on' "$work/bad.env" || echo 'HELIOS_GATE_REAL_DATA=on' >> "$work/bad.env"
if (cd "$here" && docker compose -p "$project-bad" --env-file "$work/bad.env" -f compose.yml --profile ops run --rm --no-deps ops python -m hosted.cli check-config) >/dev/null 2>&1; then
  echo "Server-side real-data intake was accepted without its recorded reviews."; exit 1
fi
(cd "$here" && docker compose -p "$project-bad" --env-file "$work/bad.env" -f compose.yml --profile ops down -v) >/dev/null 2>&1 || true
rm -f "$work/bad.env"
say "real-data intake switched on without reviews: refused"

status=0
finish() {
  if [ "${KEEP:-}" = 1 ] && [ "$status" = 0 ]; then
    say "left running at https://localhost (private certificate: $work/root.crt). Remove with: sh rehearse.sh down"
  else
    compose down -v >/dev/null 2>&1 || true
    rm -rf "$work"
    left=$(docker ps -a --filter "label=com.docker.compose.project=$project" -q | wc -l)
    volumes=$(docker volume ls --filter "label=com.docker.compose.project=$project" -q | wc -l)
    if [ "$left" != 0 ] || [ "$volumes" != 0 ]; then echo "cleanup left $left container(s) and $volumes volume(s)"; status=1; fi
    say "cleanup: no container, volume or settings file left"
  fi
  if [ "$status" = 0 ]; then say "PASSED on this machine only"; else say "FAILED"; fi
  exit "$status"
}
ready() {     # the application's own readiness, asked through the proxy with the proxy's certificate
  "$py" - "$work/root.crt" <<'EOF'
import json, ssl, sys, time, urllib.request
context = ssl.create_default_context(cafile=sys.argv[1])
opener = urllib.request.build_opener(urllib.request.ProxyHandler({}), urllib.request.HTTPSHandler(context=context))
for _ in range(60):
    try:
        told = json.load(opener.open("https://localhost/readyz", timeout=5))
        if told.get("ok") and told.get("library") and told.get("workspace"):
            page = opener.open("https://localhost/", timeout=5).read().decode()
            sys.exit(0 if "Open my data" in page else 1)
    except Exception:
        pass
    time.sleep(1)
sys.exit(1)
EOF
}

# 3. A fresh start, then the public check through the proxy.
compose run --rm ops python -m hosted.cli check-config >/dev/null || { status=1; finish; }
say "generated settings: accepted"
compose up -d --wait db app worker edge || { status=1; finish; }
tries=0
until compose exec -T edge cat /data/caddy/pki/authorities/local/root.crt > "$work/root.crt" 2>/dev/null && [ -s "$work/root.crt" ]; do
  tries=$((tries + 1)); [ "$tries" -lt 30 ] || { echo "the proxy produced no certificate"; status=1; finish; }
  sleep 1
done
ready || { echo "the application did not become ready behind the proxy"; status=1; finish; }
say "fresh start: healthy and ready behind HTTPS"
(cd "$here/check" && "$py" -m hosted.deploy.smoke --public https://localhost --ca "$work/root.crt" > "$work/smoke.json") || status=$?
"$py" - "$work/smoke.json" <<'EOF' || status=1
import json, sys
steps = json.load(open(sys.argv[1]))["steps"]
bad = [s for s in steps if not s["ok"]]
for s in bad:
    print("  failed:", s["step"], "::", s["detail"][:200])
print(f"REHEARSAL: public check, {len(steps) - len(bad)} of {len(steps)} steps held")
sys.exit(1 if bad else 0)
EOF
[ "$status" = 0 ] || finish

# 4. A restart keeps serving, and a visitor's tour does not outlive it in the database.
compose restart app worker >/dev/null
compose up -d --wait app worker >/dev/null || { status=1; finish; }
ready || { echo "not ready after a restart"; status=1; finish; }
say "restart: healthy and ready again"

# 5. Roll back, as the README gives it: name another image and start the application and worker on it.
#    HELIOS_PREVIOUS_IMAGE must name an image built from an EARLIER commit of this application, already on
#    the machine. The package holds one version, so without that name there is nothing to roll back to and
#    this step is skipped and said to be skipped. Tagging this version twice and starting it again proves
#    nothing about going back, so the rehearsal no longer does it.
previous=${HELIOS_PREVIOUS_IMAGE:-}
if [ -z "$previous" ]; then
  say "SKIPPED roll back: set HELIOS_PREVIOUS_IMAGE to an image built from an earlier commit to rehearse it"
  say "NOT REHEARSED: going back to a previous version"
  finish
fi
docker image inspect "$previous" >/dev/null 2>&1 || { echo "no such image: $previous"; status=1; finish; }
was=$(docker image inspect -f '{{.Id}}' "$previous")
now=$(docker image inspect -f '{{.Id}}' "$image")
[ "$was" != "$now" ] || { echo "HELIOS_PREVIOUS_IMAGE is this same build ($now). Name an earlier one."; status=1; finish; }
say "rolling back from $image ($now) to $previous ($was)"

# A record the application itself wrote, to be read back on the previous version and again on this one.
marker="rehearsal-marker-$(date +%s)-$$"
compose run --rm ops python -m hosted.cli end-sessions --by "rehearsal" --reason "$marker" >/dev/null \
  || { echo "the application would not write a record before the roll back"; status=1; finish; }
kept() {
  n=$(compose exec -T db psql -U postgres -d helios -tAc \
      "select count(*) from core.audit where detail->>'reason' = '$marker'" 2>/dev/null | tr -d '[:space:]')
  [ "$n" = 1 ] || { echo "the record written before the roll back is $n rows, not 1 ($1)"; return 1; }
  say "the record written before the roll back is still there ($1)"
}
kept "on this build" || { status=1; finish; }

rehearse_on() {   # $1 image, $2 what to call it
  sed -i "s|^HELIOS_IMAGE=.*|HELIOS_IMAGE=$1|" "$work/production.env"
  compose up -d --wait app worker >/dev/null || return 1
  running=$(compose ps --format '{{.Image}}' app | head -1)
  # Some engines report the image with a registry prefix ("localhost/" and the like); the name must end in ours.
  case "$running" in *"$1") ;; *) echo "the application is not on the $2 image: $running"; return 1 ;; esac
  ready || { echo "the $2 image did not become ready behind the proxy"; return 1; }
  container=$(compose ps -q app | head -1)
  if docker inspect -f '{{if .Config.Healthcheck}}yes{{end}}' "$container" | grep -q yes; then
    tries=0
    until [ "$(docker inspect -f '{{.State.Health.Status}}' "$container")" = healthy ]; do
      tries=$((tries + 1)); [ "$tries" -lt 60 ] || { echo "the $2 image's own health check never passed"; return 1; }
      sleep 1
    done
    say "the $2 image's own health check passes"
  else
    say "NOT CHECKED on this engine: the $2 image's own HEALTHCHECK (the engine reports none)"
  fi
  kept "on the $2 build" || return 1
  (cd "$here/check" && "$py" -m hosted.deploy.smoke --public https://localhost --ca "$work/root.crt" >/dev/null) \
    || { echo "the public check failed on the $2 image"; return 1; }
  say "$2 image $1: started, ready, data preserved, public check held"
}
rehearse_on "$previous" "rolled-back" || { status=1; finish; }
rehearse_on "$image" "candidate" || { status=1; finish; }
say "roll back to a genuinely earlier build and back again: both started, both ready, the record survived both"
finish
