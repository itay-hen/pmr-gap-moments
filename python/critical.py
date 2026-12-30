"""Critical transverse-field Ising chains (data of run_critical.py): gap estimates against the exact free-fermion gap,
bounds for the sizes with energy runs, checks of the cluster sampler, and Fig. 3.
python3 python/critical.py ; writes results/summary_critical.json and figures/critical_ring.pdf"""
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
import analyze; from analyze import *; from bounds import all_bounds
FIELD[0] = False; S = {}; X = np.polynomial.legendre.leggauss(16)[0]; KEY = ("R0", "R1", "R2", "M2", "M4", "W1", "fit")
fm = lambda v, e: (lambda n: f"{v:.{n}f}({round(e*10**n)})")(max(0, 1-math.floor(math.log10(e))))
Ns = [n for n in (8, 16, 32, 64, 128, 256) if glob.glob(f"{R}/crit{n}_b{4*n}_s*.txt")]; Nb = [n for n in Ns if glob.glob(f"{R}/en_crit{n}_1_15_s*.txt")]
# ---- cluster sampler against exact diagonalization, 8 spins
pulls = []
for name, b, G in (("critcheck_c8_b16", 16, 1.0), ("critcheck_g8_b8", 8, 1.5)):
    H, z = tfim_dense('c', 8, 1, 0, G)
    for o, ops in (("M", [z.sum(1)]), ("z", [z[:, i] for i in range(8)])):
        ex = Thermal(H, ops).data(b, connected=False); d, ed, r = analyse(name, 8, b, o); I = [k for k in (0, 1, 2, 3, 4, 5, 6, 7, 23, 39) if ed[k] > 0]; pulls += list((d-ex)[I]/ed[I])
S["check_pulls"] = [float(np.sqrt(np.mean(np.square(pulls)))), float(np.max(np.abs(pulls))), len(pulls)]; print("cluster sampler against exact diagonalization: rms, max, n", S["check_pulls"])
for N in Ns:
    b = 4*N; g = tfim_gap(N, 1, 1); x = load(f"crit{N}_b{b}"); u = x[:, 1]-x[:, 0]/b; h = 1e-4*b; E0 = tfim_lnZ(N, 1, 1, b)[1]
    U = -((tfim_lnZ(N, 1, 1, b+h)[0]-(b+h)*E0)-(tfim_lnZ(N, 1, 1, b-h)[0]-(b-h)*E0))/(2*h); S[f"energy_pull_{N}"] = float((u.mean()-U)/(u.std(ddof=1)/len(u)**.5))
    for o in "Mz":
        d, ed, r = analyse(f"crit{N}_b{b}", N, b, o); S[f"{N}_{o}"] = {k: r[k] for k in KEY}
        print(f"n={N} {o} gap {g:.5f} energy pull {S[f'energy_pull_{N}']:.2f} | estimate/gap: "+" ".join(f"{k} {fm(r[k][0]/g, r[k][1]/g)}" for k in KEY))
for N in Nb:
    b1 = 2.*N; b = 4*N; g = tfim_gap(N, 1, 1); lnP, e = purity(f"crit{N}", N, b1); ex = tfim_lnZ(N, 1, 1, 2*b1)[0]-2*tfim_lnZ(N, 1, 1, b1)[0]; y = []
    U = lambda t, h=1e-5: -(np.subtract(*[(lambda q: q[0]-x*q[1])(tfim_lnZ(N, 1, 1, x)) for x in (t*(1+h), t*(1-h))]))/(2*h*t)
    for p in range(2):
        for i in range(16):
            t = b1*(p+(1+X[i])/2); r = load(f"en_crit{N}_{p}_{i}"); u = r[:, 1]-r[:, 0]/t; y.append((u.mean()-U(t))/(u.std(ddof=1)/len(u)**.5))
    S[f"purity_{N}"] = [math.exp(lnP), math.exp(lnP)*e, math.exp(ex)]; S[f"energy_chi2_{N}"] = [float(np.square(y).sum()), len(y)]; print(f"n={N} purity, error, exact", S[f"purity_{N}"], "energy chi2", S[f"energy_chi2_{N}"])
    for o in "Mz":
        r = all_bounds(f"crit{N}_b{b}", N, b, o, float(N*N) if o == "M" else 1., lnP, e, b1, N*math.log(2)); S[f"bounds_{N}_{o}"] = r
        print(f"   {o} exact gap {g:.5f}: {r['gP']:.5f} <= gap <= {r['freq']:.5f} (Theorem 4), {r['thm2_trial']:.5f} (Theorem 2)")
json.dump(S, open(f"{R}/summary_critical.json", "w"), indent=1)
# ---- figure
plt.rcParams.update({"font.family": "serif", "mathtext.fontset": "cm", "font.size": 9, "axes.linewidth": .7, "xtick.direction": "in", "ytick.direction": "in", "legend.frameon": False, "legend.fontsize": 8, "savefig.bbox": "tight"})
COL = {"R0": "#1f5c99", "M2": "#be5a14", "W1": "#7a4fa3"}; MK = {"R0": "o", "M2": "s", "W1": "D"}; LAB = {"R0": r"$Q_0/Q_1$", "M2": "second moment", "W1": r"$\widehat\Delta_\omega$"}
fig, ax = plt.subplots(1, 2, figsize=(6.8, 2.8)); fine = np.arange(6, int(1.4*max(Ns)), 2)
ax[0].plot(fine, [tfim_gap(n, 1, 1) for n in fine], "k-", lw=.8, label="exact")
ax[0].errorbar(Ns, [S[f"{n}_M"]["W1"][0] for n in Ns], [S[f"{n}_M"]["W1"][1] for n in Ns], fmt=MK["W1"], color=COL["W1"], ms=4, mfc="w", capsize=2, lw=.8, label=LAB["W1"])
ax[0].plot(Nb, [S[f"bounds_{n}_M"]["freq"] for n in Nb], "_", color="k", ms=10, mew=1.3, label="bounds"); ax[0].plot(Nb, [S[f"bounds_{n}_M"]["gP"] for n in Nb], "_", color="k", ms=10, mew=1.3)
ax[0].set_xscale("log", base=2); ax[0].set_yscale("log"); ax[0].set_xlabel(r"number of spins $n$"); ax[0].set_ylabel("gap"); ax[0].legend(loc="upper right"); ax[0].set_title("(a)", fontsize=9)
for j, k in enumerate(("R0", "M2", "W1")):
    xs = [n*(1+.07*(j-1)) for n in Ns]; g = [tfim_gap(n, 1, 1) for n in Ns]
    ax[1].errorbar(xs, [S[f"{n}_M"][k][0]/q for n, q in zip(Ns, g)], [S[f"{n}_M"][k][1]/q for n, q in zip(Ns, g)], fmt=MK[k], color=COL[k], ms=4, mfc="w", capsize=2, lw=.8, label=LAB[k])
for n in Nb:
    q = tfim_gap(n, 1, 1); ax[1].plot([n], [S[f"bounds_{n}_M"]["freq"]/q], "_", color="k", ms=12, mew=1.3, label="bounds" if n == Nb[0] else None); ax[1].plot([n], [S[f"bounds_{n}_M"]["gP"]/q], "_", color="k", ms=12, mew=1.3)
ax[1].axhline(1, color="k", lw=.8, ls=":"); ax[1].axhline(1/math.tanh(math.pi/2), color=COL["R0"], lw=.8, ls="--")
ax[1].set_xscale("log", base=2); ax[1].set_xlabel(r"number of spins $n$"); ax[1].set_ylabel(r"estimate$\,/\,\Delta$"); ax[1].set_title("(b)", fontsize=9); ax[1].set_ylim(.78, 1.2); ax[1].legend(loc="upper right", ncol=2)
for a in ax: a.set_xticks(Ns); a.set_xticklabels([str(n) for n in Ns]); a.minorticks_off(); a.set_xlim(min(Ns)/1.35, max(Ns)*1.35)
OUT = os.path.join(R, "..", "figures"); fig.subplots_adjust(wspace=.28); fig.savefig(f"{OUT}/critical_ring.pdf"); fig.savefig(f"{OUT}/critical_ring.png", dpi=130)
