"""64-spin transverse-field chain and dimerized 12-spin Heisenberg chain (data of run_extra.py), compared with exact values.
python3 python/extra.py ; writes results/summary_extra.json"""
from analyze import *; import analyze
S = {}; FIELD[0] = False; X = np.polynomial.legendre.leggauss(16)[0]
fm = lambda v, e: "--" if not np.isfinite(e) or e == 0 else (lambda n: f"{v:.{n}f}({round(e*10**n)})")(max(0, 1-math.floor(math.log10(e))))
H, z = heisenberg_dense(12, weak=.5); z = np.array(z); print("z shape", z.shape)
if z.shape[0] == 12 and z.shape[1] != 12: z = z.T
E, V = np.linalg.eigh(H); GH = E[1]-E[0]; st = z@((-1.)**np.arange(12)); OPS = {"M": st, "z": z[:, 0]}
W = {}
for o, v in OPS.items(): W[o] = (V.T@(v[:, None]*V))**2
def exact_data(o, b):
    """exact Q_0..Q_3, three cosine integrals and C(tau) on the grid, by spectral sums"""
    p = np.exp(-b*(E-E[0])); p /= p.sum(); w = E[None, :]-E[:, None]; A = (W[o]*p[:, None]); m = A > 1e-15; A = A[m]; w = w[m]; L = b/2
    t = np.arange(33)*b/64; C = np.array([(A*np.exp(-x*w)).sum() for x in t]); y, g = np.polynomial.legendre.leggauss(60); y = L*(1+y)/2; g = g*L/2
    c = np.array([(A*np.exp(-x*w)).sum() for x in y]); return np.array([(g*y**k*c).sum()/F(k) for k in range(4)]+[(g*c*np.cos(2*math.pi*n*y/b)).sum() for n in (1, 2, 3)]+list(C))
U = lambda t: float((np.exp(-t*(E-E[0]))*E).sum()/np.exp(-t*(E-E[0])).sum()); lnZ = lambda b: math.log(np.exp(-b*(E-E[0])).sum())
UI = lambda t, h=1e-5: -(np.subtract(*[(lambda q: q[0]-x*q[1])(tfim_lnZ(64, 1, 1.5, x)) for x in (t+h, t-h)]))/(2*h)
PUR = {"dimer12": purity("dimer12", 12, 2., total=True)+(2.,), "ring64": purity("ring64", 64, 6.)+(6.,)}
def gl(u, N, b1): return -N*math.log(2)+sum((1-2*p)*b1/2*sum(w*u(b1*(p+(1+y)/2)) for y, w in zip(*np.polynomial.legendre.leggauss(16))) for p in range(2))
EX = {"dimer12": lnZ(4.)-2*lnZ(2.), "ring64": tfim_lnZ(64, 1, 1.5, 12.)[0]-2*tfim_lnZ(64, 1, 1.5, 6.)[0]}
for tag, u in (("dimer12", U), ("ring64", UI)):
    y = []
    for p in range(2):
        for i in range(16):
            t = PUR[tag][2]*(p+(1+X[i])/2); r = load(f"en_{tag}_{p}_{i}"); q = r[:, 1] if tag == "dimer12" else r[:, 1]-r[:, 0]/t; y.append(float((q.mean()-u(t))/(q.std(ddof=1)/len(q)**.5)))
    S[f"energy_chi2_{tag}"] = [float(np.square(y).sum()), len(y), max(map(abs, y))]; S[f"lnP_{tag}"] = [*PUR[tag][:2], float(EX[tag])]
    print(tag, "chi2, n, max", S[f"energy_chi2_{tag}"], "lnP, err, exact", S[f"lnP_{tag}"])
G64 = tfim_gap(64, 1, 1.5); S["quadrature_error"] = [gl(U, 12, 2.)-EX["dimer12"], gl(UI, 64, 6.)-EX["ring64"]]; print("quadrature errors", S["quadrature_error"])
S["gaps"] = {"dimer12": float(GH), "ring64": float(G64)}; print(S["gaps"]); pulls = []; pw = []; ratio = []
KEY = ("R0", "R1", "R2", "M2", "M4", "W1")
for b in (4, 5, 6, 8):
    for o in "Mz":
        x = load(f"dimer12_b{b}"); d, ed, r = analyse(f"dimer12_b{b}", 12, b, o, block=2); ex = exact_data(o, b); e = estimates(ex, b)
        S[f"dimer12_{o}_{b}"] = r; S[f"dimer12_{o}_{b}_exact"] = {k: float(v) for k, v in e.items()}; pl = [(d[k]-ex[k])/ed[k] for k in (0, 1, 2, 3, 4, 5, 6, 39)]; pulls += pl
        dw, ew, _ = analyse(f"dimer12_b{b}", 12, b, o, block=0); I = [0, 1, 2, 3, 4, 5, 6, 39]; pw += list(((dw-ex)/ew)[I]); ratio.append((ew/ed)[I[:7]])
        M2 = 144. if o == "M" else 1.; c, eta = certificate(d, ed, b, GH/2, M2, *PUR["dimer12"][:2], 2.); S[f"dimer12_{o}_{b}_cert"] = [[float(q) for q in c], float(eta)]
        ce, _ = certificate(ex, 0*ex, b, GH/2, M2, EX["dimer12"], 0., 2.); S[f"dimer12_{o}_{b}_cert_exact"] = [float(q) for q in ce]
        print("dimer12", b, o, len(x), "sign", x[:, -1].mean(), " & ".join(fm(*r[k]) for k in KEY+("fit",)), "| exact", [round(float(e[k]), 3) for k in KEY], "| cert", np.round(c, 3), "noise-free", np.round(ce, 3), "relerr Q", np.round(ed[:4]/d[:4], 4))
S["pulls"] = [float(np.sqrt(np.mean(np.square(pulls)))), float(np.max(np.abs(pulls))), len(pulls)]; print("moment pulls rms, max, n", S["pulls"])
S["pulls_walk"] = [float(np.sqrt(np.mean(np.square(pw)))), float(np.max(np.abs(pw))), len(pw)]; print("walk estimator", S["pulls_walk"]); S["error_ratio_walk_event"] = [float(np.min(ratio)), float(np.max(ratio))]; print("error ratio walk/event", S["error_ratio_walk_event"])
for b in (20, 24):
    for o in "Mz":
        d, ed, r = analyse(f"ring64_b{b}", 64, b, o); S[f"ring64_{o}_{b}"] = r; M2 = 4096. if o == "M" else 1.
        c, eta = certificate(d, ed, b, .5, M2, *PUR["ring64"][:2], 6.); S[f"ring64_{o}_{b}_cert"] = [[float(q) for q in c], float(eta)]
        print("ring64", b, o, " & ".join(fm(*r[k]) for k in KEY+("fit",)), "| cert", np.round(c, 3), "relerr Q", np.round(ed[:4]/d[:4], 4))
json.dump(S, open(f"{R}/summary_extra.json", "w"), indent=1)
