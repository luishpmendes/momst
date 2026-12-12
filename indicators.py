"""Computes ../motsp's indicators for every selected instance from the saved
run files, with bin/exec/indicator_calculator_exec on WORKERS (4) threads:
the reference front (the distinct nondominated union of every snapshot of
every run, crowding-truncated to 500 points), the primal-bound reference
point, and the hypervolume ratio (HVR) and normalized modified inverted
generational distance (NIGD+) of every snapshot. Writes
$RESULTS_DIR/indicators/<instance>.csv, <instance>_reference_front.txt and
<instance>_reference.txt; run files are only read. It always recomputes:
the whole stage takes about a minute."""
import concurrent.futures
import os
import subprocess

from study import instances, methods, num_weights, results, run_file, seeds, shape

workers = int(os.environ.get("WORKERS", "4"))
assert 1 <= workers
out = os.path.join(results, "indicators")
os.makedirs(out, exist_ok=True)


def indicators(instance):
    m, _ = shape(instance)
    files = [run_file(instance, method, k, seed) for method in methods for k in num_weights[m] for seed in seeds]
    missing = [f for f in files if not os.path.exists(f)]
    if missing:
        raise RuntimeError(f"{instance}: {len(missing)} run files missing, such as {missing[0]}")
    prefix = os.path.join(out, instance)
    args = [arg for i, f in enumerate(files) for arg in (f"--snapshots-{i}", f)]
    subprocess.run(["./bin/exec/indicator_calculator_exec", "--instance",
                    os.path.join(results, "instances", instance + ".txt"), "--max-num-solutions", "500", *args,
                    "--reference-front", prefix + "_reference_front.txt", "--reference", prefix + "_reference.txt",
                    "--indicators", prefix + ".csv"], check=True, capture_output=True, text=True)


with concurrent.futures.ThreadPoolExecutor(workers) as executor:
    for done, _ in enumerate(executor.map(indicators, instances), 1):
        if done % 25 == 0 or done == len(instances):
            print(f"indicators: {done}/{len(instances)} done", flush=True)
