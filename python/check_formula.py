"""Eqs. of the appended-node kernel and of the triangular-matrix form, compared at 40 digits on random walks (with repeated energies)."""
import mpmath as mp, random, itertools
mp.mp.dps = 40
def dd(t, x):       # divided difference of exp(-t x) through the bidiagonal exponential
    n = len(x); M = mp.zeros(n); 
    for i in range(n): M[i, i] = -t*x[i]
    for i in range(n-1): M[i, i+1] = 1
    return mp.expm(M, method="taylor")[0, n-1]*(-t)**(n-1)
random.seed(3); worst = 0
for q in (0, 1, 2, 3, 4):
    E = [mp.mpf(random.randint(-3, 3))/2 for _ in range(q+1)]; E[q] = E[0]; O = [mp.mpf(random.randint(-4, 4)) for _ in range(q+1)]; b = mp.mpf(3); L = b/2
    for k in range(4):
        A = mp.mpf(0)
        for j in range(q+1):
            for l in range(j+1):
                for m in itertools.combinations_with_replacement(range(j, q+1), k):   # k extra nodes among E_j..E_q
                    A += O[j]*dd(L, E[:l+1])*(-1)**(k+1)*dd(L, E[l:j+1]+E[j:]+[E[i] for i in m])
        T = mp.zeros(q+1)
        for i in range(q+1): T[i, i] = -E[i]
        for i in range(q): T[i, i+1] = -1                    # c = -1 gives the divided differences with their sign
        # nilpotent chain: x, then diag(O) times the weight tau^k/k!
        n = q+1; B = mp.zeros((k+2)*n)
        for s in range(k+2):
            for i in range(n):
                for j in range(n): B[s*n+i, s*n+j] = T[i, j]
        # Z' = T Z + diag(O) y_k ; y_k' = T y_k + y_{k-1} ; y_0 = x
        for i in range(n): B[i, n+i] = O[i]
        for s in range(1, k+1):
            for i in range(n): B[s*n+i, (s+1)*n+i] = 1
        v = mp.expm(L*B, method="taylor")[:, (k+1)*n+q]; Z = mp.matrix([v[i] for i in range(n)]); M = (mp.expm(L*T, method="taylor")*Z)[0]
        worst = max(worst, abs(A-M)/(abs(M)+mp.mpf(10)**-30))
print("appended nodes vs triangular exponential, largest relative difference:", mp.nstr(worst, 3))
