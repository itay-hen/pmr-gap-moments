"""Prepare and compile the PMRQMC driver for one model: build_pmrqmc.py outdir model N beta [G h] ; model = tfim | heis"""
import sys, os, shutil, subprocess
root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
out, model, N, beta = sys.argv[1], sys.argv[2], int(sys.argv[3]), float(sys.argv[4]); extra = list(map(float, sys.argv[5:]))
os.makedirs(out, exist_ok=True); ext = os.path.join(root, "external", "PMRQMC"); L = []
for i in range(N):
    a, b = i+1, (i+1) % N+1
    if model == "tfim":
        G, h = extra; L += [f"-1.0 {a} Z {b} Z", f"{-G} {a} X"] + ([f"{-h} {a} Z"] if h else [])
    else: L += [f"1.0 {a} Z {b} Z", f"-1.0 {a} X {b} X", f"-1.0 {a} Y {b} Y"]
open(os.path.join(out, "H.txt"), "w").write("\n".join(L)+"\n")
par = f"""#define Tsteps 200000
#define steps 1000000
#define stepsPerMeasurement {20*N}
#define beta {beta}
#define qmax 1000
#define Nbins 100
#define EXHAUSTIVE_CYCLE_SEARCH
#define GAPS_GEOMETRIC_PARAMETER 0.8
#define COMPOSITE_UPDATE_BREAK_PROBABILITY 0.9
"""
open(os.path.join(out, "parameters.hpp"), "w").write(par)
for f in ("mainQMC.hpp", "divdiff.hpp", "prepare.cpp"): shutil.copy(os.path.join(ext, f), out)
cxx = os.environ.get("CXX", "g++"); run = lambda c: subprocess.run(c, cwd=out, check=True, capture_output=True)
run([cxx, "-O2", "-std=c++11", "-w", "-o", "prepare", "prepare.cpp"]); run(["./prepare", "H.txt"])
run([cxx, "-O3", "-march=native", "-std=c++11", "-w", "-I", ".", "-I", os.path.join(root, "src")] + (["-DSTAGGERED"] if model == "heis" else []) +
    ["-o", "run", os.path.join(root, "src", "pmrqmc_moments.cpp")])
