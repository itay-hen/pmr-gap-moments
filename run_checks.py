"""PMR walk-estimator checks: (i) the unmodified PMRQMC 1.0 sampler on the four-spin chain and the six-site Heisenberg ring;
(ii) walk and event-time estimators on the same worldline samples. python3 run_checks.py [workers] ; skips finished files."""
import subprocess, os, sys, time
from concurrent.futures import ThreadPoolExecutor
W = int(sys.argv[1]) if len(sys.argv) > 1 else 4; py = sys.executable
for d, a in (("t4", ["tfim", "4", "6", "0.7", "0.13"]), ("h6", ["heis", "6", "4"])):
    if not os.path.exists(f"build/{d}/run"): subprocess.run([py, "python/build_pmrqmc.py", f"build/{d}"]+a, check=True)
J = [(f"results/pmrqmc_four_b6_s{s}.txt", ["build/t4/run", s, 25, 1200]) for s in range(1, 5)]
J += [(f"results/pmrqmc_heis6_b4_s{s}.txt", ["build/h6/run", s, 25, 1600]) for s in range(1, 5)]
J += [(f"results/walk_four_b6_s{s}.txt", ["./worldline_moments", "c", 4, 6, 1, .13, .7, 25, 6000, 2, 1000, 900+s, 1, 1]) for s in range(1, 3)]
J += [(f"results/walk_ring8_b8_s{s}.txt", ["./worldline_moments", "c", 8, 8, 1, 0, 1.5, 25, 1500, 4, 1000, 910+s, 1, 1]) for s in range(1, 3)]
def run(j):
    fn, a = j
    if os.path.exists(fn): return
    t = time.time(); r = subprocess.run(["nice"]+[str(v) for v in a], capture_output=True, text=True, check=True)
    open(fn, "w").write("# "+" ".join(map(str, a))+"\n"+r.stdout); print(fn, round(time.time()-t, 1), "s", r.stderr.strip(), flush=True)
with ThreadPoolExecutor(W) as ex: list(ex.map(run, J))
