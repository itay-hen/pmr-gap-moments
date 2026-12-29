"""All estimates of the paper from the raw batches in results/ ; jackknife over bins."""
import numpy as np, math, glob, json, sys, os
from scipy.stats import norm
from exact import *; from certificate import corrections, occupation, p0_from_purity, old_eps
R = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results"); F = math.factorial
def load(name): return np.vstack([np.loadtxt(f, ndmin=2) for f in sorted(glob.glob(f"{R}/{name}_s*.txt"))])
def connected(m, b, N, obs, block=2):
    """bin-averaged row -> connected (Q_0..Q_3, cosine integrals, correlator) ; obs 'M' or 'z'"""
    L = b/2; c = 4+40*(block+(obs == 'z')); d = m[c:c+40].copy(); a = m[2] if obs == 'M' else m[2]/N
    if FIELD[0]: d -= a*a*np.array([L**(k+1)/F(k+1) for k in range(4)]+[0]*3+[1]*33)
    return d
FIELD = [False]     # with no longitudinal field <O> vanishes by symmetry and is not subtracted
def estimates(d, b):
    """moment ratios, second- and fourth-moment estimators, nonzero-frequency ratio, cosh fit of the tail"""
    w = 2*math.pi/b; C = [2*d[0]]+[2*x for x in d[4:7]]; r = {f"R{k}": d[k]/d[k+1] for k in range(3)}
    r["M2"] = w/math.sqrt(max(C[0]/C[1]-1, 1e-300)); x = 3*(C[0]-C[1])/(C[1]-C[2])-1
    r["M4"] = 2*w/math.sqrt(x) if x > 0 else math.nan
    y = (4*C[2]-C[1])/(C[1]-C[2]); r["W1"] = w*math.sqrt(y) if y > 0 else math.nan
    return r
def fit(d, e, b, t0=0.5):
    t = np.arange(33)*b/64; s = slice(int(32*t0), 33); L = b/2; y = d[7:][s]; wt = 1/e[7:][s]**2; g = np.linspace(.02, 8, 4000)
    c = np.cosh(np.outer(g, t[s]-L))/np.cosh(g*(t[s][0]-L))[:, None]; A = (c*y*wt).sum(1)/(c*c*wt).sum(1); chi = ((y-A[:, None]*c)**2*wt).sum(1)
    i = min(max(chi.argmin(), 1), len(g)-2); q = chi[i-1:i+2]; return g[i]+(g[1]-g[0])*0.5*(q[0]-q[2])/(q[0]-2*q[1]+q[2])
def jack(x, f):
    n = len(x); m = x.mean(0); v = np.array([f((n*m-y)/(n-1)) for y in x]); return f(m), np.sqrt((n-1)*((v-v.mean(0))**2).mean(0))
def analyse(name, N, b, obs, block=2):
    x = load(name); conn = lambda m: connected(m, b, N, obs, block); d, ed = jack(x, conn)
    keys = list(estimates(d, b))+["fit"]; f = lambda m: np.array(list(estimates(conn(m), b).values())+[fit(conn(m), ed, b)])
    v, e = jack(x, f); return d, ed, {k: (float(p), float(q)) for k, p, q in zip(keys, v, e)}
def purity(tag, N, b1, n=16, total=False):
    """ln Z(2 b1)/Z(b1)^2 = -N ln 2 + int_0^{b1} U - int_{b1}^{2 b1} U, Gauss-Legendre in beta; total: second column is already U"""
    x, w = np.polynomial.legendre.leggauss(n); l = -N*math.log(2); var = 0
    for p in range(2):
        for i in range(n):
            t = b1*(p+(1+x[i])/2); r = load(f"en_{tag}_{p}_{i}"); u = r[:, 1]-(0 if total else r[:, 0]/t); s = (1-2*p)*b1*w[i]/2
            l += s*u.mean(); var += s*s*u.var(ddof=1)/len(u)
    return l, math.sqrt(var)
def certificate(d, ed, b, g, M2, lnP, elnP, b1, alpha=0.05):
    """smallest corrected ratio over k=0,1,2; the errors of Q_0..Q_3, C(b/2) and ln P are covered jointly at level 1-alpha"""
    z = norm.isf(alpha/9); P = min(1, math.exp(lnP-z*elnP)); eta = occupation(g, b, b1, p0_from_purity(P)); u, l = corrections(b, g, M2, eta, d[39]+z*ed[39])
    r = [(d[k]+z*ed[k]+u[k])/(d[k+1]-z*ed[k+1]-l[k+1]) if d[k+1]-z*ed[k+1] > l[k+1] else math.inf for k in range(3)]; return r, eta
