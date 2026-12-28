"""Figures and tables of the paper: python3 python/figures.py ; writes figures/*.pdf and results/summary.json"""
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from analyze import *; import analyze
OUT = os.path.join(R, "..", "figures"); os.makedirs(OUT, exist_ok=True); S = {}
plt.rcParams.update({"font.family": "serif", "mathtext.fontset": "cm", "font.size": 9, "axes.linewidth": .7, "xtick.direction": "in", "ytick.direction": "in", "legend.frameon": False, "legend.fontsize": 8, "savefig.bbox": "tight"})
COL = {"R0": "#1f5c99", "R1": "#be5a14", "R2": "#467d3c", "M2": "#7a4fa3", "M4": "#be5a14", "W1": "#467d3c", "fit": "#666666"}
MK = {"R0": "o", "R1": "s", "R2": "^", "M2": "D", "M4": "v", "W1": "s", "fit": "x"}
# ---- four spins
FIELD[0] = True; H, z = tfim_dense('c', 4, 1, .13, .7); gap4 = np.linalg.eigvalsh(H)[1]-np.linalg.eigvalsh(H)[0]
OPS = {"M": [z.sum(1)], "z": [z[:, i] for i in range(4)]}; TH = {o: Thermal(H, v) for o, v in OPS.items()}
fig, ax = plt.subplots(1, 2, figsize=(6.8, 2.7), sharey=True); betas = (2, 3, 4, 5, 6, 7, 8, 10, 12, 14, 20); fine = np.linspace(1.6, 21, 120); zs = []
for a, o, ttl in zip(ax, "Mz", (r"(a) $O=\sum_iZ_i$", r"(b) $O=Z_i$")):
    ex = [estimates(TH[o].data(b), b) for b in fine]; a.axhline(gap4, color="k", lw=.8, ls=":")
    for k, lab in (("R0", r"$Q_0/Q_1$"), ("M2", "second moment"), ("W1", r"$\widehat\Delta_\omega$")): a.plot(fine, [e[k] for e in ex], color=COL[k], lw=1)
    for b in betas:
        d, ed, r = analyse(f"four_b{b}", 4, b, o); e = estimates(TH[o].data(b), b); S[f"four_{o}_{b}"] = r; zs += [(r[k][0]-e[k])/r[k][1] for k in ("R0", "R1", "R2", "M2", "M4", "W1")]
        S[f"four_{o}_{b}_exact"] = {k: float(v) for k, v in e.items()}
        for k, lab in (("R0", r"$Q_0/Q_1$"), ("M2", "second moment"), ("W1", r"$\widehat\Delta_\omega$")):
            a.errorbar(b, *r[k], fmt=MK[k], color=COL[k], ms=4, mfc="w", capsize=2, lw=.8, label=lab if b == 2 and o == "M" else None)
    a.set_xlabel(r"inverse temperature $\beta$"); a.set_ylim(.2, 3.3); a.set_title(ttl, fontsize=9)
ax[0].set_ylabel("gap estimate"); ax[0].legend(loc="upper right"); ax[1].text(20.8, gap4-.17, r"$\Delta$", ha="right"); fig.subplots_adjust(wspace=.06); fig.savefig(f"{OUT}/four_spin.pdf"); fig.savefig(f"{OUT}/four_spin.png", dpi=130)
S["four_gap"] = float(gap4); S["four_z"] = [float(np.sqrt(np.mean(np.square(zs)))), float(np.max(np.abs(zs))), len(zs)]; print("four-spin pulls rms, max, n:", S["four_z"])
# ---- larger systems
FIELD[0] = False; PUR = {}
for tag, N, b1 in (("ring16", 16, 5.0), ("ring32", 32, 6.0), ("sq6", 36, 4.0)): PUR[tag] = purity(tag, N, b1)+(b1,)
for tag, N in (("ring16", 16), ("ring32", 32)):
    b1 = PUR[tag][2]; ex = tfim_lnZ(N, 1, 1.5, 2*b1)[0]-2*tfim_lnZ(N, 1, 1.5, b1)[0]; S[f"purity_{tag}"] = [math.exp(PUR[tag][0]), math.exp(PUR[tag][0])*PUR[tag][1], math.exp(ex)]
U = lambda t, h=1e-5: -(np.subtract(*[(lambda q: q[0]-x*q[1])(tfim_lnZ(NN, 1, 1.5, x)) for x in (t+h, t-h)]))/(2*h); xx = np.polynomial.legendre.leggauss(16)[0]
for tag, NN in (("ring16", 16), ("ring32", 32)):      # measured against exact energies
    y = [];
    for p in range(2):
        for i in range(16):
            t = PUR[tag][2]*(p+(1+xx[i])/2); r = load(f"en_{tag}_{p}_{i}"); u = r[:, 1]-r[:, 0]/t; y.append((u.mean()-U(t))/(u.std(ddof=1)/len(u)**.5))
    S[f"energy_chi2_{tag}"] = [float(np.square(y).sum()), len(y)]
print({k: v for k, v in S.items() if "chi2" in k})
S["purity_sq6"] = [math.exp(PUR["sq6"][0]), math.exp(PUR["sq6"][0])*PUR["sq6"][1]]; print({k: v for k, v in S.items() if "purity" in k})
G16 = tfim_gap(16, 1, 1.5); G32 = tfim_gap(32, 1, 1.5); G8 = tfim_gap(8, 1, 1.5); G44 = sparse_gap('s', 4, 1, 3.5)[0]; S["gaps"] = [G8, G16, G32, G44]
fig, ax = plt.subplots(1, 2, figsize=(6.8, 2.7), sharey=True); bs = (6, 8, 10, 12, 16, 20)
for a, o, M2, ttl in zip(ax, "Mz", (256., 1.), (r"(a) $O=\sum_iZ_i$", r"(b) $O=Z_i$")):
    a.axhline(G16, color="k", lw=.8, ls=":"); ce = []
    for b in bs:
        d, ed, r = analyse(f"ring16_b{b}", 16, b, o); S[f"ring16_{o}_{b}"] = r; c, eta = certificate(d, ed, b, .5, M2, *PUR["ring16"][:2], PUR["ring16"][2]); ce.append(min(c)); S[f"ring16_{o}_{b}_cert"] = [c, eta]
        for i, k in enumerate(("R0", "R1", "R2")): a.errorbar(b+.12*(i-1), *r[k], fmt=MK[k], color=COL[k], ms=4, mfc="w", capsize=2, lw=.8, label=rf"$Q_{i}/Q_{i+1}$" if b == 6 and o == "M" else None)
    a.plot(bs, ce, "k_-", ms=9, mew=1.3, lw=.8, label="upper bound" if o == "M" else None); a.set_ylim(.85, 2.6); a.set_xlabel(r"inverse temperature $\beta$"); a.set_title(ttl, fontsize=9)
ax[0].set_ylabel("gap estimate"); ax[0].legend(loc="upper right"); ax[1].text(5.6, G16-.02, r"$\Delta$", va="top"); fig.subplots_adjust(wspace=.06); fig.savefig(f"{OUT}/ring16.pdf"); fig.savefig(f"{OUT}/ring16.png", dpi=130)
f = lambda v, e: "--" if not np.isfinite(e) or e == 0 else (lambda n: f"{v:.{n}f}({round(e*10**n)})")(max(0, 1-math.floor(math.log10(e))))
for nm, N, b, g, gx, tag in (("ring8_b8", 8, 8, .5, G8, None), ("ring8_b12", 8, 12, .5, G8, None), ("ring16_b16", 16, 16, .5, G16, "ring16"), ("ring16_b20", 16, 20, .5, G16, "ring16"), ("ring32_b12", 32, 12, .5, G32, "ring32"), ("ring32_b20", 32, 20, .5, G32, "ring32"), ("sq4_b6", 16, 6, 1., G44, None), ("sq6_b8", 36, 8, 1., None, "sq6"), ("sq6_b12", 36, 12, 1., None, "sq6")):
    for o in "Mz":
        d, ed, r = analyse(nm, N, b, o); S[f"{nm}_{o}"] = r; c = None
        if tag: c, eta = certificate(d, ed, b, g, float(N*N) if o == "M" else 1., *PUR[tag][:2], PUR[tag][2]); S[f"{nm}_{o}_cert"] = [c, eta]
        print(nm, o, "gap", gx and round(gx, 4), " & ".join(f(*r[k]) for k in ("R0", "R1", "R2", "M2", "M4", "W1", "fit")), "cert", c and np.round(c, 3))
json.dump(S, open(f"{R}/summary.json", "w"), indent=1)
