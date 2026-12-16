#!/bin/bash
#SBATCH -J nt_fetch3
#SBATCH -p shared
#SBATCH -A hhealy_lab
#SBATCH -c 4
#SBATCH --mem=16G
#SBATCH -t 2-00:00:00
#SBATCH -o /n/netscratch/hhealy_lab/avdarling/nt_fetch3_%j.log
#SBATCH -e /n/netscratch/hhealy_lab/avdarling/nt_fetch3_%j.log
set -uo pipefail

E=/n/holylabs/hhealy_lab/Lab/avdarling_conda_envs/ww-blast-validation/bin
DST=/n/netscratch/hhealy_lab/avdarling/blast_nt
mkdir -p "$DST/.done" || exit 1
cd "$DST" || exit 1

echo "=== nt fetch v3: netscratch target, md5-verified, resumable, release-pinned"; date
echo "target: $DST"

# ---------------------------------------------------------------------------
# PREFLIGHT. v2 (job 2234702) died at 390/427 with no error line because the
# holylabs lab quota (4.0 TiB) filled: curl wrote zero-byte files and bash could
# not even append to its own log. Check writability and headroom up front so a
# full filesystem fails here, loudly, instead of 6 hours in, silently.
# ---------------------------------------------------------------------------
echo "=== preflight"
quota -g hhealy_lab /n/netscratch 2>&1 | tail -3
dd if=/dev/zero of="$DST/.wtest" bs=1M count=64 status=none 2>&1 || {
    echo "PREFLIGHT FAIL: cannot write to $DST"; exit 1; }
rm -f "$DST/.wtest"
AVAIL_KB=$(df -P "$DST" | awk 'NR==2{print $4}')
echo "filesystem avail: $((AVAIL_KB/1024/1024)) GB (nt needs ~1400 GB)"

# ---------------------------------------------------------------------------
# RELEASE PIN. NCBI republishes the whole of nt roughly weekly, reusing
# filenames, and the volume count moves (424 -> 427 between Dec 14 and Dec 15).
# Volumes from two releases search without error while duplicating some
# sequences and omitting others. Pin the release stamp at the start and abort if
# it moves mid-download: a restart is cheaper than a silently wrong database.
# ---------------------------------------------------------------------------
meta () { curl -s --max-time 180 https://ftp.ncbi.nlm.nih.gov/blast/db/nt-nucl-metadata.json; }
RELEASE=$(meta | python3 -c 'import json,sys; print(json.load(sys.stdin)["last-updated"])') || exit 1
[ -n "$RELEASE" ] || { echo "ERROR: could not read release stamp"; exit 1; }
echo "pinned NCBI release: $RELEASE"
echo "$RELEASE" > "$DST/.release"

list_volumes () { meta | grep -oE 'nt\.[0-9]+\.tar\.gz' | sed 's/\.tar\.gz$//' | sort -u; }

# Up to 3 passes for genuinely transient per-volume failures (a dropped
# connection, an md5 mismatch). Each pass retries only what has no .done marker.
for pass in 1 2 3; do
    list_volumes > /tmp/ntv.$$ || exit 1
    TOTAL=$(wc -l < /tmp/ntv.$$)
    [ "$TOTAL" -gt 100 ] || { echo "ERROR: implausible volume list ($TOTAL)"; exit 1; }
    NOW=$(meta | python3 -c 'import json,sys; print(json.load(sys.stdin)["last-updated"])')
    [ "$NOW" = "$RELEASE" ] || {
        echo "ABORT: NCBI republished mid-download ($RELEASE -> $NOW)."
        echo "Mixing releases makes a chimeric database. Wipe $DST and restart."; exit 1; }
    HAVE=$(ls "$DST/.done" 2>/dev/null | wc -l)
    echo "--- pass $pass: $HAVE/$TOTAL volumes already done"; date
    [ "$HAVE" -eq "$TOTAL" ] && break
    xargs -a /tmp/ntv.$$ -P 4 -I{} bash "$(dirname "${BASH_SOURCE[0]}")/fetch_nt_volume.sh" {} "$DST"
    echo "--- pass $pass finished"; date
done

list_volumes > /tmp/ntv.$$
TOTAL=$(wc -l < /tmp/ntv.$$)
DONE=$(ls "$DST/.done" 2>/dev/null | wc -l)
echo "=== volumes complete: $DONE / $TOTAL"
if [ "$DONE" -ne "$TOTAL" ]; then
    echo "INCOMPLETE after 3 passes. Missing:"
    comm -23 /tmp/ntv.$$ <(ls "$DST/.done" | sort) | tr '\n' ' '; echo
    rm -f /tmp/ntv.$$; exit 1
fi
rm -f /tmp/ntv.$$

echo "=== taxdb"
curl -sS -L --retry 5 --max-time 900 -o taxdb.tar.gz https://ftp.ncbi.nlm.nih.gov/blast/db/taxdb.tar.gz \
  && tar xzf taxdb.tar.gz && rm -f taxdb.tar.gz
ls -la taxdb.btd taxdb.bti || exit 1

# Final guard: every volume present, and every volume from the SAME build.
echo "=== completeness + build-consistency check"
BLASTDBCMD="$E/blastdbcmd" bash "$(dirname "${BASH_SOURCE[0]}")/resolve_blast_db.sh" "$DST/nt" || {
    echo "REJECTED -- database not usable as built"; exit 1; }

echo "=== blastdbcmd -info"
BLASTDB="$DST" "$E/blastdbcmd" -db "$DST/nt" -info | head -20
du -sh "$DST"
echo "DONE"; date
