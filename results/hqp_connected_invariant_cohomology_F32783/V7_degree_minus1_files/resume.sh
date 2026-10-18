#!/usr/bin/env bash
set -u
cd /home/assar/Projects/GC || exit 1
run_dir=results/hqp_connected_invariant_cohomology_F32783/V7_degree_minus1_files
exec 9>"$run_dir/batch.lock"
flock -n 9 || exit 1
printf '%s\n' "$$" > "$run_dir/batch.pid"
export OMP_DYNAMIC=FALSE OMP_WAIT_POLICY=PASSIVE
for arity in 4 5; do
    if [ "$arity" != 4 ]; then
        printf 'arity=%s build_start %s\n' "$arity" "$(date -Is)"
        if ! make -C hqpGraphGeneration file-cohomology-case WEIGHT=8 V=7 IO="$arity" >> "$run_dir/IO${arity}.build.log" 2>&1; then
            printf 'arity=%s build_failed\n' "$arity"
            exit 1
        fi
    fi
    printf 'arity=%s resume_or_start %s\n' "$arity" "$(date -Is)"
    printf '\nresume_or_start %s\n' "$(date -Is)" >> "$run_dir/IO${arity}.log"
    time "build/hqp_file_cohomology_w8_V7_IO${arity}" \
        results/hqp_connected_invariant_cohomology_F32783/block_ranks \
        results/hqp_connected_graph_files \
        > "$run_dir/IO${arity}.tsv" 2>> "$run_dir/IO${arity}.log"
    status=$?
    printf 'arity=%s exit=%s %s\n' "$arity" "$status" "$(date -Is)"
    if [ "$status" != 0 ]; then exit "$status"; fi
done
