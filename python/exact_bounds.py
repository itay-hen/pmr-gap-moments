"""Noise-free values of the bounds without a supplied gap: two-level example (Table I) and dimerized chain (exact
moments and purity). python3 python/exact_bounds.py"""
from analyze import *; from bounds import trial; from scipy.special import expit
def both(d, b, M2, lw_terms):
    """lw_terms(t) -> upper bound on ln W(beta) under the hypothesis that the gap is at least t"""
    eta = lambda t: float(expit(lw_terms(t))); w = 2*math.pi/b; D = d[4]-d[5]; A = w*w*(4*d[5]-d[4]); B = 3*M2/(8*w)
    def thm2(t):
        u, l = corrections(b, t, M2, eta(t), d[39]); return min([(d[k]+u[k])/(d[k+1]-l[k+1]) if d[k+1] > l[k+1] else math.inf for k in range(3)])
    return trial(lambda t: thm2(t) < t), trial(lambda t: D-A/t**2 > B*eta(t)), math.sqrt(A/D)
e = 1e-3; T = object.__new__(Thermal); T.E = np.array([0., 1.]); T.W = np.array([[0, e*e], [e*e, 1.]]); T.dia = [np.array([0., 1.])]; T.A = T.W[0]
M2 = np.linalg.norm([[0, e], [e, 1]], 2)**2
for b in (4, 8, 16, 24, 32, 48, 64):
    m, f, w1 = both(T.data(b), b, M2, lambda t: -b*t); print(f"two-level b={b}: thm2 trial {m:.9f} freq {f:.9f} W1 {w1:.6f}")
H, z = heisenberg_dense(12, weak=.5); E, V = np.linalg.eigh(H); E -= E[0]; st = z@((-1.)**np.arange(12)) if z.shape[1] == 12 else z.T@((-1.)**np.arange(12))
zz = z if z.shape[1] == 12 else z.T
b1 = 2.; p = np.exp(-b1*E); p /= p.sum(); P = (p*p).sum(); h = p0_from_purity(P); lw = math.log((1-h)/h); print("dimer exact purity", P, "gP", -lw/b1, "gap", E[1])
for o, v, M2 in (("M", st, 144.), ("z", zz[:, 0], 1.)):
    Wm = (V.T@(v[:, None]*V))**2
    for b in (4, 5, 6, 8):
        q = np.exp(-b*E); q /= q.sum(); w = E[None, :]-E[:, None]; A = Wm*q[:, None]; msk = A > 1e-18; A = A[msk]; w = w[msk]; L = b/2
        y, g = np.polynomial.legendre.leggauss(80); y = L*(1+y)/2; g = g*L/2; c = np.array([(A*np.exp(-x*w)).sum() for x in y])
        d = np.zeros(40); d[:4] = [(g*y**k*c).sum()/F(k) for k in range(4)]; d[4:7] = [(g*c*np.cos(2*math.pi*n*y/b)).sum() for n in (1, 2, 3)]; d[39] = (A*np.exp(-L*w)).sum()
        m, f, w1 = both(d, b, M2, lambda t: min(12*math.log(2)-b*t, lw-(b-b1)*t, lw*b/b1)); print(f"dimer {o} b={b}: thm2 trial {m:.4f} freq {f:.4f} W1 {w1:.4f}")
