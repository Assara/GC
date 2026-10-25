#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
result=results/hqp_output_distance_F32783/IO1_tadpole_free
mkdir -p "$result"
make -C hqpGraphGeneration test-distance > "$result/test.log" 2>&1
for weight in 1 2 3 4 5 6 7 8; do
    if test -f "$result/w$weight.log" && rg -q "^complete W=$weight seconds=" "$result/w$weight.log"; then
        continue
    fi
    printf 'weight=%s build_start %s\n' "$weight" "$(date -Is)"
    make -C hqpGraphGeneration distance-cohomology WEIGHT="$weight" > "$result/w$weight.build.log" 2>&1
    printf 'weight=%s run_start %s\n' "$weight" "$(date -Is)"
    OMP_WAIT_POLICY=PASSIVE "build/hqp_distance_cohomology_w$weight" \
        results/hqp_connected_graph_files "$result" \
        > "$result/w$weight.tsv" 2> "$result/w$weight.log"
    printf 'weight=%s complete %s\n' "$weight" "$(date -Is)"
done
awk -F '\t' '
    FNR==1 { next }
    { key=$2 SUBSEP $3; dim[key]+=$8; ri[key]+=$9; ro[key]+=$10; h[key]+=$11;
      if ($7=="same") same[key]+=$11 }
    END {
        OFS="\t";
        print "V","degree","weight","dimension","rank_in","rank_out","E1_dimension","same_vertex_E1";
        for (v=1;v<=6;++v) for (d=0;d>=-2;--d) {
            key=v SUBSEP d;
            print v,d,v-d,dim[key]+0,ri[key]+0,ro[key]+0,h[key]+0,same[key]+0;
        }
    }
' "$result"/w{1,2,3,4,5,6,7,8}.tsv > "$result/summary.tsv"
