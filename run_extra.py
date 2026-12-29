"""64-spin transverse-field chain (worldline sampler) and dimerized 12-spin Heisenberg chain (PMRQMC sampler and walk
estimator). python3 run_extra.py [workers] [name filter] ; skips finished files."""
import subprocess, os, sys, time
from concurrent.futures import ThreadPoolExecutor
import numpy as np
W = int(sys.argv[1]) if len(sys.argv) > 1 else 4; x = np.polynomial.legendre.leggauss(16)[0]; J = []
env = dict(os.environ, SPM="120", TSTEPS="100000")
if not os.path.exists("build/d12/run"): subprocess.run([sys.executable, "python/build_pmrqmc.py", "build/d12", "dimer", "12", "0", "0.5"], check=True, env=env)
node = lambda b1, p, y: round(b1*(p+(1+y)/2), 12)
for i, b in enumerate((20, 24)):
    for s in range(4): J.append((f"results/ring64_b{b}_s{s}.txt", ["./worldline_moments", "c", 64, b, 1, 0, 1.5, 50, 4000, 3, 1000, 600017+1000*(4*i+s), 0, 1]))
for p in range(2):
    for i, y in enumerate(x):
        J.append((f"results/en_ring64_{p}_{i}_s0.txt", ["./worldline_moments", "c", 64, node(6.0, p, y), 1, 0, 1.5, 50, 16000, 2, 1000, 700017+1000*(16*p+i), 0, 0]))
for b, n in ((8, 8), (6, 4), (5, 4), (4, 4)):
    for k in range(n): J.append((f"results/dimer12_b{b}_s{k}.txt", ["build/d12/run", 9000+20*b+k, 25, 800, b]))
for p in range(2):
    for i, y in enumerate(x):
        for s in range(2): J.append((f"results/en_dimer12_{p}_{i}_s{s}.txt", ["build/d12/run", 8000+100*s+16*p+i, 50, 4000, node(2.0, p, y), 24]))
if len(sys.argv) > 2: J = [j for j in J if sys.argv[2] in j[0]]
J.sort(key=lambda j: -float(j[1][4] if "dimer12_b" in j[0] else 0))
def run(j):
    fn, a = j
    if os.path.exists(fn): return
    t = time.time(); r = subprocess.run(["nice"]+[str(v) for v in a], capture_output=True, text=True, check=True)
    open(fn, "w").write("# "+" ".join(map(str, a))+"\n"+r.stdout); print(fn, round(time.time()-t, 1), "s", r.stderr.strip(), flush=True)
with ThreadPoolExecutor(W) as ex: list(ex.map(run, J))
