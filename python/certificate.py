"""The finite-temperature certificate of Theorem 2 and random tests of every inequality behind it."""
import numpy as np, math
from exact import Thermal
def p0_from_purity(P):
    """lower bound on the ground-state weight from Z(2b)/Z(b)^2 = sum p_n^2"""
    return 0.5*(1+math.sqrt(2*P-1)) if P >= 0.5 else P
def occupation(g, b, b1, p0): return (1-p0)/p0*math.exp(-(b-b1)*g)
def corrections(b, g, M2, eta, CL, kmax=4):
    """u_k and l_k: Q_k^inf <= Q_k(b)+u_k and Q_k^inf >= Q_k(b)-l_k ; CL = (upper bound on) C_b(b/2)"""
    L = b/2; a = min(M2*math.exp(-g*L), 0.5*(CL+2*eta*M2)); f = math.factorial
    th = [eta*M2*L**(k+1)/f(k+1) for k in range(kmax)]
    u = [a*sum(L**(k-j)/(f(k-j)*g**(j+1)) for j in range(k+1))+2*th[k] for k in range(kmax)]
    l = [a*L**k/(f(k)*g)+5*th[k] for k in range(kmax)]; return u, l
def old_eps(b, g, M2, dim, k):
    L = b/2; f = math.factorial
    return M2/f(k)*(f(k)*math.exp(-g*L)*sum((g*L)**j/f(j) for j in range(k+1))/g**(k+1)+L**k*math.exp(-g*L)/g+7*dim*L**(k+1)/(k+1)*math.exp(-b*g))
if __name__ == "__main__":
    rng = np.random.default_rng(5); tight = 0; n = 0; minslack = 1; certs = 0
    for _ in range(4000):
        N = rng.integers(2, 9); E = np.r_[0, np.sort(rng.exponential(1, N-1))+.05]; b = 10**rng.uniform(0, 1.7)
        o = rng.normal(size=(N, N))*10**rng.uniform(-3, 1, (N, N)); o = (o+o.T)/2; o /= np.linalg.norm(o, 2)
        T = object.__new__(Thermal); T.E = E; T.W = o**2; T.dia = [np.diag(o).copy()]; T.A = T.W[0]
        d = T.data(b); g = E[1]*rng.uniform(.3, 1); b1 = b*rng.uniform(.1, 1); P = (np.exp(-2*b1*E)).sum()/np.exp(-b1*E).sum()**2
        assert p0_from_purity(P) <= T.p0(b1)*(1+1e-12); eta = occupation(g, b, b1, p0_from_purity(P)); assert 1-T.p0(b) <= eta*(1+1e-9)+1e-15
        for et in (eta, 1-T.p0(b)):
            u, l = corrections(b, g, 1.0, et, d[7+32])
            for k in range(4):
                Qi = T.limit(k); s = 1e-14*(1+(b/2)**(k+1))+1e-12*Qi; n += 1      # rounding of the exact reference
                assert -l[k]-s <= Qi-d[k] <= u[k]+s, (Qi-d[k], u[k], l[k], N, b, k)
                tight = max(tight, (Qi-d[k])/u[k], (d[k]-Qi)/l[k]) if min(u[k], l[k]) > 1e3*s else tight
            for k in range(3):
                if d[k+1]-l[k+1] > 1e-6*d[k+1]: certs += 1; minslack = min(minslack, (d[k]+u[k])/(d[k+1]-l[k+1])/E[1]-1); assert (d[k]+u[k])/(d[k+1]-l[k+1]) >= E[1]*(1-1e-7), ((d[k]+u[k])/(d[k+1]-l[k+1]), E, b, k, d[k:k+2], u[k], l[k+1], T.limit(k), T.limit(k+1), eta, 1-T.p0(b))
    print(f"{n} two-sided moment bounds hold; largest used fraction {tight:.3f}; {certs} finite certificates, smallest relative excess over the gap {minslack:.2e}")
