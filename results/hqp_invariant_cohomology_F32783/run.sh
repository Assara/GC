#!/usr/bin/env bash
set -euo pipefail
cd /home/assar/Projects/GC
export OMP_NUM_THREADS=8 OMP_DYNAMIC=FALSE OMP_WAIT_POLICY=PASSIVE
ulimit -v 10485760
for weight in 4 5 6; do
    stem="results/hqp_invariant_cohomology_F32783/w${weight}"
    printf 'Building weight %s\n' "$weight"
    make -C hqpGraphGeneration invariant-cohomology WEIGHT="$weight" > "$stem.build.log" 2>&1
    printf 'Running weight %s\n' "$weight"
    { time "build/hqp_invariant_cohomology_w${weight}" > "$stem.tsv" 2> "$stem.log"; } 2> "$stem.time.log"
    printf 'Completed weight %s\n' "$weight"
done
