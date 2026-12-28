"""Production runs behind the figures and tables. python3 run_production.py [workers] ; skips finished files."""
import subprocess, os, sys, time
from concurrent.futures import ThreadPoolExecutor
import numpy as np
W = int(sys.argv[1]) if len(sys.argv) > 1 else 4; jobs = []
def add(name, geom, L, beta, h, G, per, sweeps, seeds=4, bins=50, ev=1, first=0):
    for s in range(first, first+seeds): jobs.append((f"results/{name}_s{s}.txt", [geom, L, beta, 1, h, G, bins, per, sweeps, 1000, 1000*len(jobs)+17, 0, ev]))
for i, b in enumerate((2, 3, 4, 5, 6, 7, 8, 10, 12, 14, 20)): add(f"four_b{b}", "c", 4, b, 0.13, 0.7, 40000, 4)
for b in (8, 12): add(f"ring8_b{b}", "c", 8, b, 0, 1.5, 24000, 2)
for b in (6, 8, 10, 12, 16, 20): add(f"ring16_b{b}", "c", 16, b, 0, 1.5, 12000 if b >= 12 else 6000, 2)
for b in (12, 20): add(f"ring32_b{b}", "c", 32, b, 0, 1.5, 6000, 3)
add("sq4_b6", "s", 4, 6, 0, 3.5, 16000, 2); add("sq6_b8", "s", 6, 8, 0, 3.5, 4000, 3)
for b in (16, 20): add(f"ring16_b{b}", "c", 16, b, 0, 1.5, 12000, 2, first=4)
add("sq6_b12", "s", 6, 12, 0, 3.5, 3000, 3)
# energies at Gauss-Legendre nodes on [0,b1] and [b1,2 b1] for Z(2 b1)/Z(b1)^2
x = np.polynomial.legendre.leggauss(16)[0]; jobs += [None]*100                 # seeds 200017, ...
for tag, geom, L, b1, G, per in (("ring16", "c", 16, 5.0, 1.5, 16000), ("ring32", "c", 32, 6.0, 1.5, 8000), ("sq6", "s", 6, 4.0, 3.5, 16000)):
    for p in range(2):
        for i, y in enumerate(x): add(f"en_{tag}_{p}_{i}", geom, L, round(b1*(p+(1+y)/2), 12), 0, G, per, 2, seeds=1, ev=0)
jobs = [j for j in jobs if j]
def run(j):
    fn, a = j
    if os.path.exists(fn): return
    t = time.time(); r = subprocess.run(["nice", "./worldline_moments"]+[str(v) for v in a], capture_output=True, text=True, check=True)
    open(fn, "w").write("# worldline_moments "+" ".join(map(str, a))+"\n"+r.stdout); print(fn, round(time.time()-t, 1), "s", r.stderr.strip(), flush=True)
with ThreadPoolExecutor(W) as ex: list(ex.map(run, jobs))
