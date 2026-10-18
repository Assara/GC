#!/usr/bin/env bash
# Run from the repository root. Existing completed matrices/ranks are reused.
set -euo pipefail
run_dir=${1:?output directory}
seeds=${2:?triangle seed directory through loop 10}
export OMP_NUM_THREADS=8 OMP_WAIT_POLICY=PASSIVE
mkdir -p "$run_dir"
flags='-std=c++23 -fno-exceptions -O3 -march=native -fopenmp -I. -IVectorSpace'
make -f GraphHomology/Makefile HOMOLOGY_FLAGS="$flags" build/odd_pair_homology > "$run_dir/build_rank.log" 2>&1
for loop in {3..10}; do
    graphs="$run_dir/graphs_L$loop"
    if [[ ! -f "$graphs/generation.complete" ]]; then
        # An interrupted generation must not be mistaken for a complete set.
        [[ ! -e "$graphs" ]]
        make -f GraphGeneration/Makefile.pipeline TRIANGLE_SPLIT_LOOP="$loop" PIPELINE_FLAGS="$flags" triangle-splits-omp > "$run_dir/build_generator_L$loop.log" 2>&1
        echo "$(date -Is) generating L=$loop"
        "build/triangle_splits_omp_L$loop" "$seeds" "$graphs" > "$run_dir/generate_L$loop.log" 2>&1
        touch "$graphs/generation.complete"
    fi
    make -f GraphHomology/Makefile HOMOLOGY_FLAGS="$flags" "build/odd_pair_complex_L$loop" > "$run_dir/build_complex_L$loop.log" 2>&1
    for parity in even odd; do
        stage="$run_dir/L${loop}_$parity"
        mkdir -p "$stage"
        if [[ ! -f "$stage/complex.complete" ]]; then
            echo "$(date -Is) building L=$loop parity=$parity"
            "build/odd_pair_complex_L$loop" "$graphs" "$parity" "$stage" > "$stage/build.log" 2>&1
            touch "$stage/complex.complete"
        fi
        echo "$(date -Is) ranks L=$loop parity=$parity"
        build/odd_pair_homology "$stage" "$loop" "$parity" >> "$stage/rank.log" 2>&1
        echo "$(date -Is) complete L=$loop parity=$parity"
    done
done
