"""Compare moment_kernel.hpp with 30-digit divided differences on random closed walks, and check Lemma 3 of
arXiv:2408.03924 (k = 1) and the appended-node formula (k = 0..3) against the same numbers."""
import subprocess, random, sys, json
import mpmath as mp
import numpy as np
mp.mp.dps = 30
def dd_table(t, x):
    """divided differences exp(-t[x_i..x_j]) for all i<=j, from the exponential of a bidiagonal matrix"""
    n = len(x); M = mp.zeros(n)
    for i in range(n):
        M[i, i] = -t*x[i]
        if i < n-1: M[i, i+1] = -t        # so that (exp M)_{ij} is the divided difference itself
    return mp.expm(M, method='taylor')
def comps(k, r):
    if r == 1: yield (k,); return
    for i in range(k+1):
        for c in comps(k-i, r-1): yield (i,)+c
def appended(E, o, beta, k):
    """Eq. (append) form: sum over splits j, r and over all placements of k extra nodes"""
    q = len(E)-1; L = beta/2; left = dd_table(L, E); s = mp.mpf(0)
    for j in range(q+1):
        Y = E[j:]
        for r in range(j+1):
            ker = mp.mpf(0)
            for c in comps(k, len(Y)):
                nodes = E[r:j+1] + [y for y, m in zip(Y, c) for _ in range(m+1)]
                ker += dd_table(L, nodes)[0, len(nodes)-1]
            s += o[j]*left[0, r]*(-1)**(k+1)*ker
    return o[0]*s/dd_table(beta, E)[0, q]     # includes division by k!
def quadrature(E, o, beta, fs, panels=2, deg=24):
    """composite Gauss-Legendre reference; the divided-difference tables are shared by all weights"""
    q = len(E)-1; w = dd_table(beta, E)[0, q]; h = beta/2/panels; tot = [mp.mpf(0)]*len(fs)
    for p in range(panels):
        for x, g in NODES:
            t = h*(p+(1+x)/2); A = dd_table(beta-t, E); B = dd_table(t, E)
            c = sum(o[j]*A[0, j]*B[j, q] for j in range(q+1))*g*h/2
            tot = [s+f(t)*c for s, f in zip(tot, fs)]
    return [o[0]*s/w for s in tot]
NODES = [(mp.findroot(lambda x: mp.legendre(24, x), mp.mpf(x0)),) for x0 in np.polynomial.legendre.leggauss(24)[0]]
NODES = [(x, 2/((1-x*x)*mp.diff(lambda y: mp.legendre(24, y), x)**2)) for (x,) in NODES]
def one(arg):
    (q, beta, E, o), line = arg; v = list(map(float, line.split())); r = {}
    Em = [mp.mpf(x) for x in E]; om = [mp.mpf(x) for x in o]; b = mp.mpf(beta)
    fs = [lambda t, k=k: t**k/mp.factorial(k) for k in range(4)] + [lambda t, j=j: mp.cos(2*mp.pi*j*t/b) for j in (1, 2, 3)]
    ref = quadrature(Em, om, b, fs)
    r["series_vs_quadrature"] = max(float(abs(v[w]-x)/(abs(x)+1e-3)) for w, x in enumerate(ref))
    r["appended_vs_series"] = max(float(abs(v[k]-appended(Em, om, b, k))/(abs(ref[k])+1e-3)) for k in range(4)) if q <= 4 else 0.
    A = dd_table(b-b/8, Em); B = dd_table(b/8, Em)
    x = om[0]*sum(om[j]*A[0, j]*B[j, q] for j in range(q+1))/dd_table(b, Em)[0, q]
    r["correlator"] = float(abs(v[7+8]-x)); return r
rnd = random.Random(7); worst = {"series_vs_quadrature": 0, "appended_vs_series": 0, "correlator": 0}
cases = []
for q, beta in [(0, 2.), (2, 1.), (4, 3.), (3, 6.), (6, 8.), (8, 4.)]:
    E = [round(rnd.uniform(-3, 3), 3) for _ in range(q)]; E = (E + E[:1]) if q else [0.7]
    if q > 4: E[2] = E[1]                    # confluent nodes
    o = [rnd.choice([-1., 1., .5, 2.]) for _ in range(q)]; o = (o + o[:1]) if q else [1.5]
    cases.append((q, beta, E, o))
inp = "".join(f"{q} {b}\n{' '.join(map(repr,E))}\n{' '.join(map(repr,o))}\n" for q, b, E, o in cases)
res = subprocess.run([sys.argv[1]], input=inp, capture_output=True, text=True, check=True).stdout.strip().split("\n")
if __name__ == "__main__":
    import multiprocessing as mpr
    with mpr.get_context("fork").Pool(4) as pool:
        for r in pool.imap(one, list(zip(cases, res))):
            print(r, flush=True); worst = {k: max(worst[k], r[k]) for k in worst}
    print(json.dumps(worst))
    assert max(worst.values()) < 1e-10
