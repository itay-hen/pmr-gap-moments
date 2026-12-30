"""Self-contained bounds: gap lower bound from the purity, Theorem 2 with a trial gap, and the nonzero-frequency bound.
python3 python/bounds.py ; writes results/summary_bounds.json"""
import analyze; from analyze import *
from scipy.special import expit
ALPHA = 0.05; Z = norm.isf(ALPHA/9)
def trial(excluded, hi=1e-3):
    """smallest x (to bisection accuracy) from which on all trial gaps are excluded; excluded() is monotone"""
    while not excluded(hi):
        hi *= 2
        if hi > 1e6: return math.inf
    lo = hi/2 if hi > 1e-3 else 0.
    for _ in range(60):
        mid = (lo+hi)/2
        if excluded(mid): hi = mid
        else: lo = mid
    return hi
def all_bounds(name, N, b, obs, M2, lnP, elnP, b1, dim_ln, block=2, g=None):
    x = analyze.load(name); conn = lambda m: connected(m, b, N, obs, block); d, ed = jack(x, conn)
    Plo = math.exp(lnP-Z*elnP); h = p0_from_purity(min(Plo, 1)); lw = math.log((1-h)/h) if h < 1 else -math.inf
    gP = max(0., -lw/b1)
    def eta(t): return float(expit(min(dim_ln-b*t, lw-(b-b1)*t, lw*b/b1)))
    def thm2(t, et):
        u, l = corrections(b, t, M2, et, max(0., d[39]+Z*ed[39]))
        return min([(max(0., d[k]+Z*ed[k])+u[k])/(d[k+1]-Z*ed[k+1]-l[k+1]) if d[k+1]-Z*ed[k+1] > l[k+1] else math.inf for k in range(3)])
    w = 2*math.pi/b; rows = np.array([conn(m) for m in x]); D = rows[:, 4]-rows[:, 5]; A = w*w*(4*rows[:, 5]-rows[:, 4]); B = 3*M2/(8*w)
    def lcb(y): v = D-y*A; return v.mean()-Z*v.std(ddof=1)/math.sqrt(len(v))
    d0 = lcb(0.)
    r = {"gP": gP, "Plo": Plo, "W1": math.sqrt(A.mean()/D.mean()) if A.mean() > 0 and D.mean() > 0 else math.nan,
         "thm2_trial": trial(lambda t: thm2(t, eta(t)) < t), "freq": trial(lambda t: min(d0, lcb(1/t**2)) > B*eta(t)),
         "freq_T0": trial(lambda t: min(d0, lcb(1/t**2)) > 0)}
    if g: r["thm2_g"] = thm2(g, occupation(g, b, b1, p0_from_purity(min(1, Plo))))
    return r
if __name__ == "__main__":
    FIELD[0] = False; S = {}; up = lambda v: "inf" if not np.isfinite(v) else f"{math.ceil(v*1000)/1000:.3f}"
    CASES = [("ring16", 16, 5., .5, (6, 8, 10, 12, 16, 20), tfim_gap(16, 1, 1.5)), ("ring32", 32, 6., .5, (12, 20), tfim_gap(32, 1, 1.5)), ("ring64", 64, 6., .5, (20, 24), tfim_gap(64, 1, 1.5)), ("sq6", 36, 4., 1., (8, 12), 1.92107995), ("dimer12", 12, 2., 2.6430425472662193/2, (4, 5, 6, 8), 2.6430425472662193)]
    for tag, N, b1, g, bs, gap in CASES:
        lnP, e = purity(tag, N, b1, total=(tag == "dimer12"))
        for b in bs:
            for o in "Mz":
                r = all_bounds(f"{tag}_b{b}", N, b, o, float(N*N) if o == "M" else 1., lnP, e, b1, N*math.log(2), g=g); S[f"{tag}_{o}_{b}"] = r
                print(f"{tag:8s} b={b:3d} {o} gap {gap:.4f} | gP {r['gP']:.4f} | thm2 with supplied g {up(r['thm2_g'])} | thm2 trial {up(r['thm2_trial'])} | freq {up(r['freq'])} | W1 {r['W1']:.4f}")
    json.dump(S, open(f"{R}/summary_bounds.json", "w"), indent=1)
