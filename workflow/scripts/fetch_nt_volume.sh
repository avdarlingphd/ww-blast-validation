#!/bin/bash
# Fetch, verify, extract and clean up ONE nt volume. Idempotent: a .done marker means finished.
set -uo pipefail
V="$1"; DST="$2"
BASE=https://ftp.ncbi.nlm.nih.gov/blast/db

[ -f "$DST/.done/$V" ] && exit 0
cd "$DST" || exit 1

curl -sS -L --retry 5 --retry-delay 10 --max-time 300 -o "$V.tar.gz.md5" "$BASE/$V.tar.gz.md5" || {
    echo "MD5-FETCH-FAIL $V" >&2; exit 1; }

# Reuse a tarball the serial job already pulled, but only if its md5 matches. A mismatched or
# half-written file is deleted and refetched whole: resuming into a corrupt file would append
# to garbage, and a corrupt volume extracts into a database that searches fine but is wrong.
if ! md5sum -c --status "$V.tar.gz.md5" 2>/dev/null; then
    rm -f "$V.tar.gz"
    curl -sS -L --retry 5 --retry-delay 10 --max-time 7200 -o "$V.tar.gz" "$BASE/$V.tar.gz" || {
        echo "DOWNLOAD-FAIL $V" >&2; exit 1; }
    md5sum -c --status "$V.tar.gz.md5" || { echo "MD5-MISMATCH $V" >&2; exit 1; }
fi

tar xzf "$V.tar.gz" || { echo "TAR-FAIL $V" >&2; exit 1; }
rm -f "$V.tar.gz" "$V.tar.gz.md5"
mkdir -p "$DST/.done"; touch "$DST/.done/$V"
echo "ok $V"
