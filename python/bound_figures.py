"""(i) frequency bound with the occupation from monotone energy integration (no quadrature), (ii) Fig. 2, the 16-spin
chain with both bounds. python3 python/bound_figures.py ; writes figures/ring16_bounds.pdf"""
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
import analyze; from analyze import *; from bounds import trial, all_bounds; from scipy.special import expit
FIELD[0] = False
def monotone(tag, N, b1, name, b, obs, M2, total=False):
    """34 one-sided limits (32 lower and one upper energy limit, one frequency contrast) at joint level 95%"""
    z = norm.isf(0.05/34); X = np.polynomial.legendre.leggauss(16)[0]; T = []; lo = []
    for p in range(2):
        for i in range(16):
            t = b1*(p+(1+X[i])/2); r = load(f"en_{tag}_{p}_{i}"); u = r[:, 1]-(0 if total else r[:, 0]/t); se = u.std(ddof=1)/math.sqrt(len(u)); T.append(t); lo.append(u.mean()-z*se)
    top = u.mean()+z*se; T = np.array(T); lo = np.maximum.accumulate(np.array(lo)[::-1])[::-1]
    S = N*math.log(2)-np.cumsum(np.diff(np.r_[0, T])*lo)+T*top; assert S.min() > 0
    T = np.r_[0, T]; lW = np.r_[math.log(2.0**N-1), np.log(np.expm1(S))]; k = T <= b; T = T[k]; lW = lW[k]
    x = load(name); rows = np.array([connected(m, b, N, obs, 2) for m in x]); w = 2*math.pi/b; D = rows[:, 4]-rows[:, 5]; A = w*w*(4*rows[:, 5]-rows[:, 4]); B = 3*M2/(8*w)
    lcb = lambda y: (lambda v: v.mean()-z*v.std(ddof=1)/math.sqrt(len(v)))(D-y*A); d0 = lcb(0.)
    return trial(lambda t: min(d0, lcb(1/t**2)) > B*float(expit(np.min(lW-(b-T)*t))))
for tag, N, b1, name, b in (("ring16", 16, 5., "ring16_b16", 16), ("ring16", 16, 5., "ring16_b20", 20), ("ring32", 32, 6., "ring32_b20", 20), ("ring64", 64, 6., "ring64_b24", 24), ("sq6", 36, 4., "sq6_b8", 8), ("sq6", 36, 4., "sq6_b12", 12), ("dimer12", 12, 2., "dimer12_b8", 8)):
    print("monotone", name, "M", round(monotone(tag, N, b1, name, b, "M", float(N*N), total=(tag == "dimer12")), 4))
plt.rcParams.update({"font.family": "serif", "mathtext.fontset": "cm", "font.size": 9, "axes.linewidth": .7, "xtick.direction": "in", "ytick.direction": "in", "legend.frameon": False, "legend.fontsize": 8, "savefig.bbox": "tight"})
COL = {"R0": "#1f5c99", "R1": "#be5a14", "R2": "#467d3c", "W1": "#7a4fa3"}; MK = {"R0": "o", "R1": "s", "R2": "^", "W1": "D"}
G16 = tfim_gap(16, 1, 1.5); lnP, e = purity("ring16", 16, 5.); fig, ax = plt.subplots(1, 2, figsize=(6.8, 2.8), sharey=True); bs = (6, 8, 10, 12, 16, 20)
for a, o, M2, ttl in zip(ax, "Mz", (256., 1.), (r"(a) $O=\sum_iZ_i$", r"(b) $O=Z_i$")):
    a.axhline(G16, color="k", lw=.8, ls=":"); c2 = []; cf = []
    for b in bs:
        d, ed, r = analyse(f"ring16_b{b}", 16, b, o); q = all_bounds(f"ring16_b{b}", 16, b, o, M2, lnP, e, 5., 16*math.log(2)); c2.append(q["thm2_trial"]); cf.append(q["freq"])
        for i, k in enumerate(("R0", "R1", "R2", "W1")): a.errorbar(b+.14*(i-1.5), *r[k], fmt=MK[k], color=COL[k], ms=3.5, mfc="w", capsize=2, lw=.8, label=(rf"$Q_{i}/Q_{i+1}$" if i < 3 else r"$\widehat\Delta_\omega$") if b == 6 and o == "M" else None)
    a.plot(bs, c2, "k_-", ms=9, mew=1.3, lw=.8, label="bound, Theorem 2" if o == "z" else None); a.plot(bs, cf, "_--", color=COL["W1"], ms=9, mew=1.3, lw=.8, label="bound, Theorem 4" if o == "z" else None)
    a.set_ylim(.85, 2.6); a.set_xlabel(r"inverse temperature $\beta$"); a.set_title(ttl, fontsize=9); a.legend(loc="upper right", ncol=2 if o == "M" else 1)
ax[0].set_ylabel("gap estimate"); ax[1].text(5.6, G16-.02, r"$\Delta$", va="top"); fig.subplots_adjust(wspace=.06); OUT = os.path.join(R, "..", "figures"); fig.savefig(f"{OUT}/ring16_bounds.pdf"); fig.savefig(f"{OUT}/ring16_bounds.png", dpi=130)
