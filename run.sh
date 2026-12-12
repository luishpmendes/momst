#!/bin/bash
# Reproduces the whole study, resumably: instances, build, tests, solver runs,
# hypervolume, then the analysis (HVR and NIGD+, CSV tables, statistical
# tests and plots), every generated file under $RESULTS_DIR. Rerunning it
# skips every finished instance, run and hypervolume file; the analysis is
# always redone from the run files.
# Environment: RESULTS_DIR (results), INSTANCES (all 130, space-separated),
# NUM_RUNS (5) and WORKERS (4).
set -euo pipefail
cd "$(dirname "$(realpath "$0")")"
export RESULTS_DIR="${RESULTS_DIR:-results}"
mkdir -p "${RESULTS_DIR}/logs"
exec > >(tee -a "${RESULTS_DIR}/logs/run.log") 2>&1
echo "=== run.sh started $(date -Is)"

# The plotting scripts need the packages in requirements.txt; installing them
# first stops a run with a missing package before the experiments.
if [ ! -f .venv/bin/activate ]
then
    python3 -m venv .venv
fi
source .venv/bin/activate
python3 -m pip install --quiet --upgrade -r requirements.txt

make execs
./instance_generator.sh
./instance_parser.sh
make tests INSTANCES_DIR="${RESULTS_DIR}/instances"

python3 runner.py
python3 indicators.py
python3 results_aggregator.py
python3 metrics_stats.py
python3 plotter.py
echo "=== run.sh finished $(date -Is)"
