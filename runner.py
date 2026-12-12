"""Runs the study's solver runs and hypervolume computations, in parallel and
resumably. Configuration comes from the environment, as set by run.sh:
RESULTS_DIR (results), INSTANCES (all 130, space-separated), NUM_RUNS (5) and
WORKERS (4).

Solve stage: one job is (instance, weight count, seed); its four methods run
back to back on the job's worker, each pinned to that worker's core with
taskset, in an order rotated by the run index. A run whose file exists is
skipped: weighted_sum_solver_exec writes it under a temporary name and renames
it once complete. Jobs are queued largest first.

Hypervolume stage: one task per instance, needing every run file of the
instance; it is skipped when the instance's CSV already covers exactly those
files and is newer than all of them."""
import concurrent.futures
import csv
import itertools
import logging
import os
import queue
import subprocess
import threading

from study import instances, methods, num_weights, results, run_file, seeds, shape

workers = int(os.environ.get("WORKERS", "4"))
assert 1 <= workers

os.makedirs(os.path.join(results, "logs"), exist_ok=True)
logging.basicConfig(level=logging.INFO, format="%(asctime)s %(message)s", datefmt="%Y-%m-%dT%H:%M:%S",
                    handlers=[logging.FileHandler(os.path.join(results, "logs", "runner.log")),
                              logging.StreamHandler()])
log = logging.getLogger()


def run_parallel(task, items, initializer=None):
    """Runs task on every item with WORKERS threads; the first failure stops."""
    with concurrent.futures.ThreadPoolExecutor(workers, initializer=initializer) as executor:
        futures = [executor.submit(task, item) for item in items]
        for done, future in enumerate(concurrent.futures.as_completed(futures), 1):
            try:
                future.result()
            except Exception as error:
                log.error("FAILED: %s %s", error, getattr(error, "stderr", "") or "")
                executor.shutdown(cancel_futures=True)
                raise
            if done % 50 == 0 or done == len(futures):
                log.info("%s: %d/%d done", task.__name__, done, len(futures))


# shortcut: CPUs 0..WORKERS-1 are distinct physical cores on the study machine
# (logical CPUs i and i + 8 are siblings); read the topology on another machine.
cpus = queue.Queue()
for cpu in range(workers):
    cpus.put(cpu)
local = threading.local()
executed = itertools.count()


def pin():
    local.cpu = cpus.get()


def solve(job):
    instance, k, index, seed = job
    os.makedirs(os.path.join(results, "fronts", instance), exist_ok=True)
    rotation = index % len(methods)
    for method in methods[rotation:] + methods[:rotation]:
        path = run_file(instance, method, k, seed)
        if os.path.exists(path):
            continue
        output = subprocess.run(["taskset", "-c", str(local.cpu), "./bin/exec/weighted_sum_solver_exec",
                                 "--instance", os.path.join(results, "instances", instance + ".txt"),
                                 "--method", method, "--num-weights", str(k), "--seed", str(seed),
                                 "--snapshots", path], check=True, capture_output=True, text=True)
        next(executed)
        log.info("%s %s k=%d seed=%d cpu=%d %ss", instance, method, k, seed, local.cpu, output.stdout.strip())


def hypervolume(instance):
    m, _ = shape(instance)
    files = [run_file(instance, method, k, seed) for method in methods for k in num_weights[m] for seed in seeds]
    missing = [f for f in files if not os.path.exists(f)]
    if missing:
        raise RuntimeError(f"{instance}: {len(missing)} run files missing, such as {missing[0]}")
    out = os.path.join(results, "hypervolume", instance + ".csv")
    reference = os.path.join(results, "hypervolume", instance + "_reference_point.txt")
    # Both outputs must be newer than every run file; the CSV, published last,
    # must also cover exactly these runs.
    if all(os.path.exists(o) and all(os.path.getmtime(f) <= os.path.getmtime(o) for f in files)
           for o in (out, reference)):
        with open(out) as f:
            if {row["file"] for row in csv.DictReader(f)} == set(files):
                return
    args = [arg for i, f in enumerate(files) for arg in (f"--snapshots-{i}", f)]
    subprocess.run(["./bin/exec/hypervolume_calculator_exec", *args, "--hypervolume", out,
                    "--reference-point", reference], check=True, capture_output=True, text=True)
    log.info("%s hypervolume done", instance)


jobs = [(instance, k, index, seed) for instance in instances for k in num_weights[shape(instance)[0]]
        for index, seed in enumerate(seeds)]
# Largest first, by the cost of one run: about n^2 log n per weight.
jobs.sort(key=lambda job: -shape(job[0])[1] ** 2 * job[1])

log.info("solve: %d instances, %d seeds, %d jobs of %d runs, %d workers",
         len(instances), len(seeds), len(jobs), len(methods), workers)
run_parallel(solve, jobs, initializer=pin)
num_executed = next(executed)
log.info("solve: %d runs executed, %d already done", num_executed, len(jobs) * len(methods) - num_executed)

os.makedirs(os.path.join(results, "hypervolume"), exist_ok=True)
run_parallel(hypervolume, instances)
