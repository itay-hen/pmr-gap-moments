"""Exact references: dense thermal moments of small spin models, free fermions for the transverse-field ring,
sparse ground states for the 4x4 lattice."""
import numpy as np, math
NPOW, NCOS, NGRID = 4, 3, 32
def bits(N): return 1-2*((np.arange(2**N)[:, None] >> np.arange(N)) & 1)     # z_i = +-1
def bonds(geom, L):
    if geom == 'c': return [(i, (i+1) % L) for i in range(L)]
    return [(x+L*y, (x+1) % L+L*y) for y in range(L) for x in range(L)]+[(x+L*y, x+L*((y+1) % L)) for y in range(L) for x in range(L)]
def tfim_dense(geom, L, J, h, G):
    bd = bonds(geom, L); N = L if geom == 'c' else L*L; z = bits(N); n = 2**N
    H = np.diag(-J*sum(z[:, i]*z[:, j] for i, j in bd)-h*z.sum(1)).astype(float)
    for i in range(N): H[np.arange(n), np.arange(n) ^ (1 << i)] -= G
    return H, z
def heisenberg_dense(N, Jz=1.0, Jxy=1.0, weak=1.0):
    """sum_i Jz Z Z - Jxy (X X + Y Y), the antiferromagnet after the bipartite rotation that removes the signs;
    every other bond is multiplied by weak"""
    z = bits(N); n = 2**N; H = np.zeros((n, n))
    for i in range(N):
        j = (i+1) % N; w = weak if i % 2 else 1.0; H[np.arange(n), np.arange(n)] += w*Jz*z[:, i]*z[:, j]
        f = np.where(z[:, i] != z[:, j])[0]; H[f, f ^ (1 << i) ^ (1 << j)] -= 2*w*Jxy
    return H, z
class Thermal:
    """Exact moments for the diagonal observables whose rows are given in ops; results are averaged over ops."""
    def __init__(s, H, ops):
        s.E, U = np.linalg.eigh(H); s.E -= s.E[0]; s.W = 0; s.dia = []
        for o in ops:
            O = U.T@(o[:, None]*U); s.W = s.W+O**2/len(ops); s.dia.append(np.diag(O).copy())
        s.A = s.W[0]
    def data(s, b, connected=True):
        """(J_k/k!, k<4 ; cos-weighted integrals over [0,beta/2], j=1..3 ; correlator on the grid)"""
        E = s.E; L = b/2; p = np.exp(-b*E); p /= p.sum(); D = E[None, :]-E[:, None]
        deg = abs(D) < 1e-9; d = np.where(deg, 1.0, D); P = p[:, None]*s.W; r = []
        for k in range(NPOW):      # int_0^L tau^k/k! e^{-d tau}; the sum over ordered pairs contains the images
            x = d*L; t = np.exp(-x)*sum(x**j/math.factorial(j) for j in range(k+1)); v = (1-t)/d**(k+1)
            small = abs(x) < 1e-2
            ser = L**(k+1)*sum((-x)**m/(math.factorial(m)*math.factorial(k)*(k+m+1)) for m in range(9))
            r.append((P*np.where(deg, L**(k+1)/math.factorial(k+1), np.where(small, ser, v))).sum())
        for j in range(1, NCOS+1):
            w = 2*np.pi*j/b; r.append(0.5*(s.W*np.where(deg, 0, (p[:, None]-p[None, :])*d/(d*d+w*w))).sum())
        C = [(P*np.exp(-L*l/NGRID*D)).sum() for l in range(NGRID+1)]
        r = np.array(r+C)
        if connected:
            m2 = np.mean([(p*x).sum()**2 for x in s.dia])
            r -= m2*np.array([L**(k+1)/math.factorial(k+1) for k in range(NPOW)]+[0]*NCOS+[1]*(NGRID+1))
        return r
    def p0(s, b): return 1/np.exp(-b*s.E).sum()
    def limit(s, k): return (s.A[1:]/s.E[1:]**(k+1)).sum()
def modes(N, J, G):
    e = lambda k: 2*np.sqrt(J*J+G*G-2*J*G*np.cos(k)); m = np.arange(N)
    ns = e((2*m+1)*np.pi/N); r = e(2*m*np.pi/N); r[0] = 2*(G-J); return ns, r     # r[0] carries its sign
def tfim_gap(N, J, G):
    ns, r = modes(N, J, G); return -0.5*r.sum()+r.min()+0.5*ns.sum()
def tfim_lnZ(N, J, G, b):
    """ln Z of the periodic ring (N even) from the two parity sectors; returns ln Z + b E_0 and E_0"""
    ns, r = modes(N, J, G); E0 = -0.5*ns.sum(); e1 = -0.5*r.sum()-E0
    a = np.prod(1+np.exp(-b*ns))+np.prod(1-np.exp(-b*ns)); c = np.prod(1+np.exp(-b*r))-np.prod(1-np.exp(-b*r))
    return math.log(0.5*(a+math.exp(-b*e1)*c)), E0
def sparse_gap(geom, L, J, G):
    import scipy.sparse as sp, scipy.sparse.linalg as sl
    bd = bonds(geom, L); N = L if geom == 'c' else L*L; n = 2**N; z = bits(N); D = -J*sum(z[:, i]*z[:, j] for i, j in bd).astype(float)
    idx = np.arange(n)
    def mv(v):
        v = v.ravel(); r = D*v
        for i in range(N): r = r-G*v[idx ^ (1 << i)]
        return r
    w = np.sort(sl.eigsh(sl.LinearOperator((n, n), matvec=mv, dtype=float), k=2, which='SA', return_eigenvectors=False)); return w[1]-w[0], w[0]
if __name__ == "__main__":
    H, z = tfim_dense('c', 8, 1, 0, 1.5); E = np.linalg.eigvalsh(H)
    print("gap ring 8, dense / free fermions:", E[1]-E[0], tfim_gap(8, 1, 1.5))
    for b in (.3, 2., 6.): l, E0 = tfim_lnZ(8, 1, 1.5, b); print("ln Z:", b, np.log(np.exp(-b*(E-E[0])).sum()), l, E[0]-E0)
