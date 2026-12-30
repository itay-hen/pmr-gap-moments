"""Critical transverse-field Ising chains (Gamma = 1) with the cluster sampler: moments at beta = 4n (four runs, sixteen for n = 64), energies at the 32
Gauss-Legendre temperatures on [0, 2n] and [2n, 4n] for n = 8 and 16, and two checks against exact diagonalization.
python3 run_critical.py [workers] [name filter] ; skips finished files."""
import subprocess, os, sys, time
from concurrent.futures import ThreadPoolExecutor
import numpy as np
W = int(sys.argv[1]) if len(sys.argv) > 1 else 4; x = np.polynomial.legendre.leggauss(16)[0]; J = []
PER = {8: 4000, 16: 4000, 32: 2000, 64: 1000, 128: 400, 256: 100}
for s in range(4):
    J.append((f"results/critcheck_c8_b16_s{s}.txt", ["./cluster_moments", "c", 8, 16, 1, 0, 1, 50, 2000, 1, 500, 100+s, 0, 1]))
    J.append((f"results/critcheck_g8_b8_s{s}.txt", ["./cluster_moments", "c", 8, 8, 1, 0, 1.5, 50, 2000, 1, 500, 200+s, 0, 1]))
for N in PER:
    for s in range(4): J.append((f"results/crit{N}_b{4*N}_s{s}.txt", ["./cluster_moments", "c", N, 4*N, 1, 0, 1, 50, PER[N], 3, 300, 810017+1000*N+s, 0, 1]))
for k in range(12): J.append((f"results/crit64_b256_s{k+4}.txt", ["./cluster_moments", "c", 64, 256, 1, 0, 1, 50, 1000, 3, 300, 920411+k, 0, 1]))
for N in (8, 16):
    for p in range(2):
        for i, y in enumerate(x):
            J.append((f"results/en_crit{N}_{p}_{i}_s0.txt", ["./cluster_moments", "c", N, round(2*N*(p+(1+y)/2), 12), 1, 0, 1, 50, 8000, 3, 300, 910017+1000*N+16*p+i, 0, 0]))
if len(sys.argv) > 2: J = [j for j in J if sys.argv[2] in j[0]]
def run(j):
    fn, a = j
    if os.path.exists(fn): return
    t = time.time(); r = subprocess.run(["nice"]+[str(v) for v in a], capture_output=True, text=True, check=True)
    open(fn, "w").write("# "+" ".join(map(str, a))+"\n"+r.stdout); print(fn, round(time.time()-t, 1), "s", r.stderr.strip(), flush=True)
with ThreadPoolExecutor(W) as ex: list(ex.map(run, J))
