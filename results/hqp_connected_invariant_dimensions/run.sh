#!/usr/bin/env bash
set -euo pipefail
cd /home/assar/Projects/GC
export OMP_NUM_THREADS=8 OMP_DYNAMIC=FALSE OMP_WAIT_POLICY=PASSIVE
ulimit -v 10485760
for vertices in 6 7; do
    for excess in 0 1 2; do
        total=$((2*vertices+excess))
        stem="results/hqp_connected_invariant_dimensions/V${vertices}_degree_minus${excess}"
        printf 'Building V=%s degree=-%s Total=%s\n' "$vertices" "$excess" "$total"
        make -C hqpGraphGeneration connected V="$vertices" TOTAL="$total" > "$stem.build.log" 2>&1
        printf 'Running V=%s degree=-%s\n' "$vertices" "$excess"
        { time "build/hqp_connected_V${vertices}_T${total}" > "$stem.log"; } 2> "$stem.time.log"
        tail -1 "$stem.log"
    done
done
printf 'Completed all six cases.\n'
