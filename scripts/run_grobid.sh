#!/usr/bin/env bash
#
# run_grobid.sh — start the GROBID full-text extraction service (Docker, port 8070).
#
# GROBID parses PDFs into TEI XML; pharmacolib.extract.pdf turns that into
# clean prose + structured tables.
#
# TLS-intercepting proxy / SSL errors:
#   GROBID is a Java service. When it makes outbound HTTPS calls (e.g. CrossRef header
#   consolidation) through a TLS-intercepting corporate proxy, the JVM rejects the
#   proxy's certificate with:
#     PKIX path building failed ... unable to find valid certification path to requested target
#   Two independent mitigations:
#     1. The Python client (extract.pdf) now disables consolidation by default
#        (GROBID_CONSOLIDATE=0), so GROBID makes NO outbound HTTPS call — the error
#        cannot occur for normal extraction. This needs no change here.
#     2. To make the GROBID JVM TRUST the proxy (so consolidation can be re-enabled),
#        set GROBID_CA_CERT to a PEM file containing the proxy CA (or the full system
#        bundle). This script mounts it and imports every cert into the JVM truststore
#        before starting GROBID. (Java has no "disable verification" flag, so trusting
#        the proxy CA is the working equivalent of "ignore the SSL check".)
#        e.g.  GROBID_CA_CERT=/etc/ssl/certs/ca-certificates.crt scripts/run_grobid.sh
#
# IMAGE CHOICE (automatic):
#   The image is chosen by CPU capability unless GROBID_IMAGE is set explicitly:
#     AVX2 present -> lfoppiano/grobid:0.9.0-full (Deep-Learning; better table parsing)
#     no AVX2      -> lfoppiano/grobid:0.9.0-crf  (CRF-only; runs on any CPU / VM)
#   The -full image bundles TensorFlow, whose prebuilt binary needs AVX2 and crashes
#   immediately (SIGILL) on a CPU without it — hence the auto-fallback to -crf.
#
# Env overrides:
#   GROBID_IMAGE    docker image (default: auto by AVX2 — see above)
#   GROBID_PORT     host port (default: 8070)
#   GROBID_MEM      container memory limit (default: 8g)
#   GROBID_CA_CERT  PEM file (proxy CA or bundle) to import into the JVM truststore

set -euo pipefail

# Auto-select the image by AVX2 support unless GROBID_IMAGE is set explicitly.
if [[ -z "${GROBID_IMAGE:-}" ]]; then
    if grep -qw avx2 /proc/cpuinfo 2>/dev/null; then
        GROBID_IMAGE="lfoppiano/grobid:0.9.0-full"
        echo "AVX2 detected — using Deep-Learning GROBID image (${GROBID_IMAGE})."
    else
        GROBID_IMAGE="lfoppiano/grobid:0.9.0-crf"
        echo "No AVX2 on this CPU — using CRF-only GROBID image (${GROBID_IMAGE})."
    fi
fi
GROBID_PORT="${GROBID_PORT:-8070}"
# 8g, not the 4g this used to default to. At 4g the service is killed outright by a long PDF —
# the client sees RemoteDisconnected rather than an error, because the process is gone mid-
# request, and whatever else was in flight dies with it. It has happened twice here: a
# 997-page proceedings volume, and drug_defibrotide/unknown_2016.pdf at 97 pages, which is
# under the 100-page cap in extract/pdf.py and so is not stopped before the send.
GROBID_MEM="${GROBID_MEM:-8g}"
GROBID_CA_CERT="${GROBID_CA_CERT:-}"
CONTAINER_NAME="pharmacolibrary-grobid"

# If it's already running, just report and exit.
if docker ps --filter "name=${CONTAINER_NAME}" --filter "status=running" --format '{{.Names}}' \
        | grep -q "${CONTAINER_NAME}"; then
    echo "GROBID already running at http://localhost:${GROBID_PORT} (container ${CONTAINER_NAME})"
    exit 0
fi

# Remove any leftover container with the same name (stopped or crashed).
docker rm -f "${CONTAINER_NAME}" >/dev/null 2>&1 || true

# Guard: a -full image explicitly requested on a CPU without AVX2 will SIGILL-crash.
if [[ "${GROBID_IMAGE}" == *-full ]] && ! grep -qw avx2 /proc/cpuinfo 2>/dev/null; then
    echo "WARNING: '${GROBID_IMAGE}' bundles TensorFlow, which needs AVX2, but this CPU" >&2
    echo "         has no avx2 flag. It will likely crash (SIGILL); use the -crf image." >&2
fi

# Build the docker run argument list.
run_args=(
    --name "${CONTAINER_NAME}"
    --init
    --memory "${GROBID_MEM}"
    -p "${GROBID_PORT}:8070"
)

if [[ -n "${GROBID_CA_CERT}" ]]; then
    if [[ ! -f "${GROBID_CA_CERT}" ]]; then
        echo "ERROR: GROBID_CA_CERT='${GROBID_CA_CERT}' not found." >&2
        exit 1
    fi
    echo "Trusting proxy CA from ${GROBID_CA_CERT} in the GROBID JVM truststore."
    run_args+=( -v "${GROBID_CA_CERT}:/tmp/proxy-ca.crt:ro" )
    # Override the CMD (entrypoint stays /tini): import every cert from the mounted PEM
    # into the JVM cacerts, then start the GROBID service.
    cmd=( bash -c '
        set -e
        CRT=/tmp/proxy-ca.crt
        CACERTS="${JAVA_HOME}/lib/security/cacerts"
        tmpd=$(mktemp -d)
        # Split a (possibly multi-cert) PEM bundle into individual certs.
        csplit -z -s -f "$tmpd/ca-" -b "%03d.crt" "$CRT" \
            "/-----BEGIN CERTIFICATE-----/" "{*}" 2>/dev/null || cp "$CRT" "$tmpd/ca-000.crt"
        n=0
        for c in "$tmpd"/ca-*.crt; do
            [ -s "$c" ] || continue
            keytool -importcert -noprompt -trustcacerts -alias "proxy-ca-$n" -file "$c" \
                -keystore "$CACERTS" -storepass changeit >/dev/null 2>&1 && n=$((n+1)) || true
        done
        echo "[run_grobid] imported $n CA certificate(s) into ${CACERTS}"
        cd /opt/grobid && exec ./grobid-service/bin/grobid-service
    ' )
fi

echo "Starting GROBID (${GROBID_IMAGE}) on port ${GROBID_PORT} ..."
# Foreground run; Ctrl-C to stop. The container is removed on the next run.
if [[ -n "${GROBID_CA_CERT}" ]]; then
    docker run "${run_args[@]}" "${GROBID_IMAGE}" "${cmd[@]}"
else
    docker run "${run_args[@]}" "${GROBID_IMAGE}"
fi
