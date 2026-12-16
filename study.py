"""The study's configuration, shared by runner.py, results_aggregator.py and
plotter.py so that they agree on the selection. RESULTS_DIR (results),
INSTANCES (all 130, space-separated) and NUM_RUNS (5) come from the
environment, as set by run.sh. Importing it moves to the repository root."""
import itertools
import os

os.chdir(os.path.dirname(os.path.abspath(__file__)))

methods = ["barycentric", "canonical barycentric", "grid", "low discrepancy", "random"]
# Valid "grid" sizes C(H + m - 1, m - 1) for m objectives, as levels 1-5.
num_weights = {2: [21, 45, 91, 190, 378], 3: [21, 45, 91, 190, 378],
               4: [20, 35, 84, 165, 364], 5: [15, 35, 70, 210, 330]}
num_snapshots = 5
# The first seeds of ../motsp/run.sh.
all_seeds = [829249666, 948391020, 437349832, 224971284, 318762008, 248020142, 145603336, 842216060,
             795652969, 290822624, 527829361, 406480597, 524127926, 802682008, 761754044, 684835752,
             330881998, 525728155, 864672239, 510218942, 636182588, 199650424, 724231466, 623485821,
             553462928, 321870976, 470702405, 874358826, 872284682, 348372676]
all_instances = [f"kro{''.join(letters)}{n}" for n in (100, 200, 500, 1000, 2000)
                 for m in range(2, 6) for letters in itertools.combinations("ABCDE", m)]

results = os.environ.get("RESULTS_DIR", "results")
instances = os.environ.get("INSTANCES", " ".join(all_instances)).split()
seeds = all_seeds[:int(os.environ.get("NUM_RUNS", "5"))]
assert instances and set(instances) <= set(all_instances), "unknown instance in INSTANCES"
assert 1 <= len(seeds) <= len(all_seeds), "NUM_RUNS must be 1 to 30"


def shape(instance):
    """(num_objectives, num_vertices) from the name, such as kroABC200."""
    letters = instance[3:].rstrip("0123456789")
    return len(letters), int(instance[3 + len(letters):])


def run_file(instance, method, k, seed):
    """The run's snapshots file; the method has "_" for " "."""
    return os.path.join(results, "fronts", instance, f"{method.replace(' ', '_')}_{k}_{seed}.txt")
