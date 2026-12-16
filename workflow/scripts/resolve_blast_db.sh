#!/bin/bash
# Resolve a usable BLAST nt database and prove it is COMPLETE before any read is searched.
#
# Why this exists (2026-12-10): the pipeline used to hard-code one pinned path. FAS RC's shared
# nt snapshots live on netscratch and are purged on ~90-day retention, so the 2026_09 copy v4 was
# BLASTed against simply disappeared mid-project. Worse, the surviving mirrors were INCOMPLETE
# rather than absent: nt/2026_11 held 87 of the 404 volumes its own nt.nal listed, with a truncated
# final tarball. A database like that searches fine and returns fewer competing hits, which silently
# inflates confirmation rates -- the validation would have looked like it worked. So: never trust a
# path, verify the volume set.
#
# Usage:  resolve_blast_db.sh [candidate_db_prefix ...]
# Prints the first COMPLETE candidate's prefix on stdout; diagnostics go to stderr.
# Exits non-zero if none qualify, rather than falling back to a partial database.
set -uo pipefail

check_db() {
    local db="$1"
    local dir base nal
    dir="$(dirname "$db")"; base="$(basename "$db")"

    [ -d "$dir" ] || { echo "  no such directory" >&2; return 1; }

    # taxdb.btd/.bti sit beside the volumes; without them BLAST cannot resolve sscinames, and the
    # whole read-level rule set keys off subject scientific names.
    [ -s "$dir/taxdb.btd" ] || { echo "  taxdb.btd missing (sscinames would come back empty)" >&2; return 1; }

    nal="$dir/$base.nal"
    if [ -f "$nal" ]; then
        # Multi-volume database: every volume the alias lists must actually be on disk.
        local listed missing
        listed=$(grep -h '^DBLIST' "$nal" | sed 's/^DBLIST//')
        [ -n "$listed" ] || { echo "  $base.nal has no DBLIST line" >&2; return 1; }
        missing=0; total=0
        for v in $listed; do
            total=$((total+1))
            [ -s "$dir/$v.nin" ] || missing=$((missing+1))
        done
        if [ "$missing" -gt 0 ]; then
            echo "  INCOMPLETE: $missing of $total volumes in $base.nal are missing on disk" >&2
            return 1
        fi
        echo "  $total/$total volumes present" >&2
    else
        [ -s "$dir/$base.nin" ] || { echo "  neither $base.nal nor $base.nin found" >&2; return 1; }
        echo "  single-volume database" >&2
    fi

    # Volumes present is not the same as volumes CONSISTENT. NCBI republishes the whole nt every
    # week or so, reusing the same filenames, so a download that spans a release boundary yields a
    # chimera: some volumes from the old build, some from the new. The alias check above passes it
    # happily. Such a database searches without error while duplicating some sequences and missing
    # others, so verify every volume reports the same build date.
    #
    # Cached in .build_verified (keyed to the alias) because 400+ blastdbcmd calls should not run
    # once per BLAST job.
    if [ -f "$nal" ]; then
        local stamp="$dir/.build_verified"
        if [ -f "$stamp" ] && [ "$stamp" -nt "$nal" ]; then
            echo "  build uniformity: cached OK ($(cat "$stamp"))" >&2
        elif [ -n "${BLASTDBCMD:-}" ] && [ -x "${BLASTDBCMD:-}" ]; then
            local dates first odd
            dates=$(for v in $listed; do
                        BLASTDB="$dir" "$BLASTDBCMD" -db "$dir/$v" -info 2>/dev/null \
                          | grep -m1 -i '^Date:' | sed 's/[[:space:]]*Longest.*//'
                    done | sort | uniq -c | sort -rn)
            first=$(echo "$dates" | head -1 | sed 's/^ *[0-9]* *//')
            odd=$(echo "$dates" | wc -l)
            if [ "$odd" -ne 1 ]; then
                echo "  MIXED BUILDS: volumes come from more than one nt release" >&2
                echo "$dates" | sed 's/^/    /' >&2
                echo "  a mixed database duplicates some sequences and omits others" >&2
                return 1
            fi
            echo "$first" > "$stamp"
            echo "  build uniformity: all volumes $first" >&2
        fi
    fi

    # Final authority: let BLAST itself open the database and report its size.
    if [ -n "${BLASTDBCMD:-}" ] && [ -x "${BLASTDBCMD:-}" ]; then
        "$BLASTDBCMD" -db "$db" -info >/dev/null 2>&1 || {
            echo "  blastdbcmd could not open it" >&2; return 1; }
    fi
    return 0
}

for db in "$@"; do
    echo "checking $db" >&2
    if check_db "$db"; then
        echo "  OK" >&2
        echo "$db"
        exit 0
    fi
done

echo "ERROR: no complete BLAST nt database among the candidates: $*" >&2
echo "A PARTIAL database is not an acceptable fallback: fewer competing hits means reads confirm" >&2
echo "by default and the validation silently overstates its confirmation rate." >&2
exit 1
