# Helios hosted service: one image for the web application, the worker and the operator tools.
# Build it from a context made by hosted/deploy/build_context.py, never from the repository root.
FROM ubuntu:24.04

ENV DEBIAN_FRONTEND=noninteractive PYTHONDONTWRITEBYTECODE=1 PYTHONUNBUFFERED=1 \
    PIP_NO_CACHE_DIR=1 PIP_DISABLE_PIP_VERSION_CHECK=1 PATH=/opt/venv/bin:$PATH

# A build behind an inspecting proxy needs that proxy's CA while it downloads (and package downloads over
# HTTPS). The file is empty otherwise; either way it is removed again before the image is finished.
ARG APT_HTTPS=0
COPY extra-ca.crt /tmp/extra-ca.crt
COPY requirements.txt /tmp/requirements.txt

# Python 3.12 and the PostgreSQL 16 client tools (pg_dump and pg_restore, for backup and restore only).
# The base image's own packages are brought up to date first, so published fixes are not left out.
RUN if [ "$APT_HTTPS" = 1 ]; then sed -i 's|http://|https://|g' /etc/apt/sources.list.d/ubuntu.sources \
      && printf 'Acquire::https::CAInfo "/tmp/extra-ca.crt";\n' > /etc/apt/apt.conf.d/99build-ca; fi \
 && apt-get update \
 && apt-get upgrade -y --no-install-recommends \
 && apt-get install -y --no-install-recommends python3 python3-venv postgresql-client-16 ca-certificates tzdata \
 && rm -rf /var/lib/apt/lists/* /etc/apt/apt.conf.d/99build-ca \
 && sed -i 's|https://|http://|g' /etc/apt/sources.list.d/ubuntu.sources

# The installer and the tools that build an environment are removed once the packages are in: nothing
# installs into a running image.
RUN python3 -m venv /opt/venv \
 && if [ -s /tmp/extra-ca.crt ]; then cat /etc/ssl/certs/ca-certificates.crt /tmp/extra-ca.crt > /tmp/build-ca.crt; \
    else cp /etc/ssl/certs/ca-certificates.crt /tmp/build-ca.crt; fi \
 && /opt/venv/bin/pip install --cert /tmp/build-ca.crt --require-virtualenv -r /tmp/requirements.txt \
 && /opt/venv/bin/python -m pip uninstall -y pip \
 && apt-get purge -y python3-venv python3.12-venv python3-pip-whl python3-setuptools-whl \
 && rm -f /tmp/extra-ca.crt /tmp/build-ca.crt /tmp/requirements.txt

RUN useradd --system --uid 10001 --user-group --no-create-home --shell /usr/sbin/nologin helios \
 && mkdir -p /run/helios /var/lib/helios/models /var/lib/helios/ledger /var/lib/helios/backups \
 && chown -R helios:helios /run/helios /var/lib/helios

COPY --chown=root:root app /app
WORKDIR /app
# The notices for every package installed above, written from the packages themselves.
RUN python -m hosted.notices /app/THIRD-PARTY-NOTICES.txt
USER helios

ENV HELIOS_SCRATCH_DIR=/run/helios/scratch HELIOS_DEMO_DIR=/run/helios/demo \
    HELIOS_MODEL_DIR=/var/lib/helios/models HELIOS_LEDGER_DIR=/var/lib/helios/ledger
EXPOSE 8080
HEALTHCHECK --interval=30s --timeout=5s --start-period=20s --retries=3 \
  CMD ["python", "-c", "import urllib.request,sys; sys.exit(0 if urllib.request.urlopen('http://127.0.0.1:8080/healthz', timeout=4).status == 200 else 1)"]
# hosted.serve is uvicorn with two worker processes and a listening socket bound as TCP, so small responses
# are not held back by Nagle's algorithm (see hosted/serve.py for the measurement).
CMD ["python", "-m", "hosted.serve"]
