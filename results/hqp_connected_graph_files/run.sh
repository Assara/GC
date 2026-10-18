#!/usr/bin/env bash
set -euo pipefail
cd /home/assar/Projects/GC
export OMP_NUM_THREADS=8 OMP_DYNAMIC=FALSE OMP_WAIT_POLICY=PASSIVE
ulimit -c 0
for vertices in 6 7 8 9; do
    for excess in 0 1 2; do
        total=$((2*vertices+excess))
        directory="results/hqp_connected_graph_files/V${vertices}_H$((2*total))"
        mkdir -p "$directory"
        printf 'Building V=%s half_edges=%s\n' "$vertices" "$((2*total))"
        make -C hqpGraphGeneration save-connected V="$vertices" TOTAL="$total" > "$directory/build.log" 2>&1
        printf 'Generating V=%s half_edges=%s\n' "$vertices" "$((2*total))"
        if { time "build/hqp_save_connected_V${vertices}_T${total}" "$directory" > "$directory/run.log"; } 2> "$directory/time.log"; then
            printf 'Completed V=%s half_edges=%s\n' "$vertices" "$((2*total))"
            tail -1 "$directory/run.log"
        else
            status=$?
            printf 'Stopped V=%s half_edges=%s exit=%s; completed layer files retained.\n' "$vertices" "$((2*total))" "$status"
            exit "$status"
        fi
    done
done
printf 'Completed the planned survey through V=9, half_edges=40.\n'
