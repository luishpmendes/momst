#!/bin/bash
# Generates the kroE variants that exist nowhere else (kroE200, kroE500,
# kroE1000, kroE2000) with ../motsp's generator and fixed seeds, using the
# settings of ../motsp/instance_generator.sh. Every other variant is an input
# in instances/: TSPLIB, Lust's, or the file ../motsp generated.
set -euo pipefail
cd "$(dirname "$(realpath "$0")")"
out="${RESULTS_DIR:-results}/instances/tsp"
mkdir -p "${out}"

make instance_generator_exec

declare -A seeds=([200]=271828182 [500]=314159265 [1000]=161803398 [2000]=141421356)

for n in "${!seeds[@]}"
do
    file="${out}/kroE${n}.tsp"
    # Skipping existing files makes the step resumable; output is deterministic.
    if [ ! -f "${file}" ]
    then
        ./bin/exec/instance_generator_exec --id E --n "${n}" \
            --max-x 4000 --max-y 2000 --seed "${seeds[$n]}" > "${file}.tmp"
        mv "${file}.tmp" "${file}"
    fi
done
