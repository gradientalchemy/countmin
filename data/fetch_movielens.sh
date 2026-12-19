#!/bin/bash
# Verify the MovieLens release and build the key trace (see DATA.md).
set -euo pipefail
cd "$(dirname "$0")"
URL=https://files.grouplens.org/datasets/movielens/ml-latest-small.zip
RATINGS_SHA=aa289ca83157595d0df6aea1be6a4ded676ddc4385472e8313a8ed9805352646 # ratings.csv of the 2018-09-26 release
TRACE_SHA=02b9ec7aac5c7fe0be4e757905123d5978b37c04e7ba4097b681c05a024ed8eb   # derived trace (make_trace.py)
sha() { if command -v sha256sum >/dev/null; then sha256sum "$1" | cut -d' ' -f1; else shasum -a 256 "$1" | cut -d' ' -f1; fi; }
ZIP_SHA=696d65a3dfceac7c45750ad32df2c259311949efec81f0f144fdfb91ebc9e436 # ml-latest-small.zip as served (checked 2026-12-17)
if [ -n "${ML_ZIP:-}" ]; then
  cp "$ML_ZIP" ml-latest-small.zip
else
  rc=0
  curl -fsSL -o ml-latest-small.zip "$URL" || rc=$?
  if [ $rc = 60 ]; then
    # The GroupLens server does not send its intermediate certificate, so some systems (e.g. Ubuntu) cannot verify
    # TLS. Integrity does not depend on TLS here: the zip is checked against the pinned SHA-256 below before use.
    echo "note: TLS chain of files.grouplens.org could not be verified (curl error 60); retrying without certificate" >&2
    echo "      verification -- the download is accepted only if its SHA-256 equals the pinned value." >&2
    curl -fsSLk -o ml-latest-small.zip "$URL"
  elif [ $rc != 0 ]; then
    echo "ERROR: download failed (curl exit $rc)" >&2; exit 1
  fi
fi
got=$(sha ml-latest-small.zip)
if [ "$got" != "$ZIP_SHA" ]; then
  echo "WARNING: ml-latest-small.zip has sha256 $got, not the pinned $ZIP_SHA." >&2
  if [ -z "${ML_ZIP:-}" ]; then
    echo "ERROR: refusing an unverified download." >&2
    rm -f ml-latest-small.zip; exit 1
  fi
  echo "Local copy: continuing; ratings.csv is checked next." >&2
fi
rm -rf ml-latest-small
unzip -q ml-latest-small.zip
got=$(sha ml-latest-small/ratings.csv)
if [ "$got" != "$RATINGS_SHA" ]; then
  echo "ERROR: ml-latest-small/ratings.csv has sha256 $got, expected $RATINGS_SHA." >&2
  echo "GroupLens may have regenerated 'ml-latest-small'. The paper used the release generated on 2018-09-26 (100836 ratings)." >&2
  exit 1
fi
python3 -I make_trace.py ml-latest-small/ratings.csv ml_trace_movieids_dense.txt
got=$(sha ml_trace_movieids_dense.txt)
[ "$got" = "$TRACE_SHA" ] || {
  echo "ERROR: trace sha256 $got, expected $TRACE_SHA" >&2; exit 1
}
echo "OK: data/ml_trace_movieids_dense.txt (100836 events) verified"
