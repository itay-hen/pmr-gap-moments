"""Two-level counterexample: raw ratio, nonzero-frequency ratio and corrected bound (g = 1/2, no purity input)."""
from analyze import *
e = 1e-3; T = object.__new__(Thermal); T.E = np.array([0., 1.]); T.W = np.array([[0, e*e], [e*e, 1.]]); T.dia = [np.array([0., 1.])]; T.A = T.W[0]
M2 = np.linalg.norm([[0, e], [e, 1]], 2)**2
for b in (4, 8, 16, 24, 32, 48, 64):
    d = T.data(b); r = estimates(d, b); W = math.exp(-b*.5); c = []
    for eta in (W, 1-T.p0(b)):
        u, l = corrections(b, .5, M2, eta, d[39]); c.append((d[0]+u[0])/(d[1]-l[1]) if d[1] > l[1] else math.inf)
    eo = [old_eps(b, .5, M2, 2, k) for k in (0, 1)]; print(b, f"R0 {r['R0']:.4f} M2 {r['M2']:.4f} W1 {r['W1']:.6f} bound(g only) {c[0]:.5f} bound(true occ) {c[1]:.5f} v20 {(d[0]+eo[0])/(d[1]-eo[1]) if d[1]>eo[1] else math.inf:.5f}")
