#!/bin/bash
# Builds the 130 MOMST instances: for n = 100, 200, 500, 1000 and 2000, every
# combination of 2 to 5 of kroA-kroE, one TSPLIB EUC_2D file per objective.
# Inputs come from instances/ or, failing that, from the variants written by
# instance_generator.sh.
set -euo pipefail
cd "$(dirname "$(realpath "$0")")"
out="${RESULTS_DIR:-results}/instances"
mkdir -p "${out}"

make instance_parser_exec

letters=(A B C D E)

for n in 100 200 500 1000 2000
do
    # Bit l of mask selects letter l, so names list the letters in order.
    for ((mask=1;mask<32;mask++))
    do
        name=kro
        args=()
        i=0
        for ((l=0;l<5;l++))
        do
            if (( mask >> l & 1 ))
            then
                tsp="instances/kro${letters[l]}${n}.tsp"
                [ -f "${tsp}" ] || tsp="${out}/tsp/kro${letters[l]}${n}.tsp"
                name+=${letters[l]}
                args+=(--instance-$i "${tsp}")
                i=$((i+1))
            fi
        done
        file="${out}/${name}${n}.txt"
        # Skipping existing files makes the step resumable; output is deterministic.
        if (( i >= 2 )) && [ ! -f "${file}" ]
        then
            ./bin/exec/instance_parser_exec "${args[@]}" > "${file}.tmp"
            mv "${file}.tmp" "${file}"
        fi
    done
done
