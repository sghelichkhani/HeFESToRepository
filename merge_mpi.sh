#!/bin/bash
# merge_mpi.sh - Merge rank-specific HeFESTo output files after MPI run.
#
# With contiguous T block distribution, each rank's output contains
# a contiguous chunk of T rows. Merging is simply concatenating in
# rank order (header from rank 0, data from all ranks in order).
#
# Usage: ./merge_mpi.sh <nranks> [directory]

set -e

NRANKS=${1:?Usage: merge_mpi.sh <nranks> [directory]}
DIR=${2:-.}

merge_fort() {
    local unit=$1
    local nheader=${2:-1}

    local merged="$DIR/fort.$unit"
    local first=$(printf "$DIR/fort.%s.%04d" "$unit" 0)

    if [ ! -f "$first" ]; then
        return
    fi

    # Header + data from rank 0
    cat "$first" > "$merged"

    # Data from ranks 1..N-1 (skip header lines)
    for ((r=1; r<NRANKS; r++)); do
        local rfile=$(printf "$DIR/fort.%s.%04d" "$unit" $r)
        if [ -f "$rfile" ]; then
            tail -n +$((nheader + 1)) "$rfile" >> "$merged"
        fi
    done

    echo "  fort.$unit: $(( $(wc -l < "$merged") - $nheader )) data lines"
}

echo "Merging $NRANKS ranks from $DIR ..."

# fort.56 has 2 header lines (parameter set + column names)
merge_fort 56 2

# Other fort files have 1 header line
for F in 57 58 59 61 62 63 64 65 66 661 67 68 69 75 89 97 99; do
    merge_fort "$F"
done

# Merge diagnostic files (concatenate with rank labels)
for NAME in qout log; do
    MERGED="$DIR/$NAME"
    > "$MERGED"
    for ((r=0; r<NRANKS; r++)); do
        RFILE=$(printf "$DIR/%s.%04d" "$NAME" $r)
        if [ -f "$RFILE" ]; then
            echo "=== Rank $r ===" >> "$MERGED"
            cat "$RFILE" >> "$MERGED"
        fi
    done
    echo "  $NAME: merged"
done

echo "Done. Merged results in $DIR/"
