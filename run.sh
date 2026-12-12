#!/bin/bash
# Reproduces the whole study: instances, build, tests, timed runs, hypervolume,
# CSV tables and plots. INSTANCES="kroAB100 ..." and NUM_RUNS=<n> override the
# defaults for a quick smoke run.
set -euo pipefail
path=$(dirname "$(realpath "$0")")
cd "${path}"

instances=(${INSTANCES:-kroAB100 kroAC100 kroAD100 kroAE100 kroBC100 kroBD100 kroBE100 kroCD100 kroCE100 kroDE100 kroABC100 kroABD100 kroABE100 kroACD100 kroACE100 kroADE100 kroBCD100 kroBCE100 kroBDE100 kroCDE100 kroAB150 kroAB200})
methods=(barycentric grid "low discrepancy" random)
# Valid "grid" sizes for two and three objectives: C(H + 2, 2) for H = 5, 8, 12, 18, 26.
num_weights=(21 45 91 190 378)
# The first 30 seeds of ../motsp/run.sh.
seeds=(829249666 948391020 437349832 224971284 318762008 248020142 145603336 842216060 795652969 290822624 527829361 406480597 524127926 802682008 761754044 684835752 330881998 525728155 864672239 510218942 636182588 199650424 724231466 623485821 553462928 321870976 470702405 874358826 872284682 348372676)
seeds=("${seeds[@]:0:${NUM_RUNS:-30}}")

# The plotting scripts need the packages in requirements.txt; installing them
# first stops a run with a missing package before the experiments.
if [ ! -f .venv/bin/activate ]
then
    python3 -m venv .venv
fi
source .venv/bin/activate
python3 -m pip install --quiet --upgrade -r requirements.txt

./instance_parser.sh
make execs
make tests

# Every run uses the same single core, so timings share one set of conditions.
pin=()
if command -v taskset > /dev/null
then
    pin=(taskset -c $(($(nproc) - 1)))
fi

rm -rf pareto results
mkdir -p pareto results/hypervolume
echo "instance,method,num_weights,seed,pareto,time_seconds" > results/runtime.csv

# Serial runs; the methods run back to back at each weight count.
for seed in "${seeds[@]}"
do
    for instance in "${instances[@]}"
    do
        for k in "${num_weights[@]}"
        do
            for method in "${methods[@]}"
            do
                pareto="pareto/${instance}_${method// /_}_${k}_${seed}.txt"
                time=$("${pin[@]}" ./bin/exec/weighted_sum_solver_exec \
                    --instance "instances/${instance}.txt" \
                    --method "${method}" \
                    --num-weights "${k}" \
                    --seed "${seed}" \
                    --pareto "${pareto}")
                echo "${instance},${method},${k},${seed},${pareto},${time}" >> results/runtime.csv
            done
        done
    done
    echo "Seed ${seed} done."
done

# One reference point per instance, common to every method, count and run.
for instance in "${instances[@]}"
do
    args=()
    i=0
    for pareto in pareto/${instance}_*.txt
    do
        args+=(--pareto-$i "${pareto}")
        i=$((i+1))
    done
    ./bin/exec/hypervolume_calculator_exec "${args[@]}" \
        --hypervolume "results/hypervolume/${instance}.csv" \
        --reference-point "results/hypervolume/${instance}_reference_point.txt"
done

python3 results_aggregator.py
python3 plotter.py
