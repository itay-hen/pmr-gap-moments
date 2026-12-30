"""Exact thermal moments of the total magnetization of the critical chain at beta = 4n from the Lanczos spectral measures
of M|m> in the lowest eigenstates m (only the two lowest carry thermal weight at beta*gap = 2 pi), and the comparison of
the 16-spin cluster-sampler batches with them.
python3 python/critical_exact.py [sizes, default 8 12 16 20] ; writes results/summary_critical_exact.json"""
import sys, math, json, os, numpy as np, scipy.sparse.linalg as sl
from exact import tfim_gap, NPOW, NCOS, NGRID
import analyze; from analyze import estimates, analyse, R
analyze.FIELD[0] = False
def setup(N):
    idx=np.arange(2**N); z=1-2*((idx[:,None]>>np.arange(N))&1).astype(np.int8)
    D=-(z*np.roll(z,-1,axis=1)).sum(1).astype(float); M=z.sum(1).astype(float); del z
    def mv(v):
        t=v.reshape([2]*N); r=D*v
        for a in range(N): r-=np.flip(t,axis=a).reshape(-1)
        return r
    return mv,M
def measure(mv,v,K):
    nrm=np.linalg.norm(v); q=v/nrm; qp=np.zeros_like(q); a=[]; b=[]; bt=0
    for k in range(K):
        w=mv(q)-bt*qp; al=q@w; w-=al*q; a.append(al); bt=np.linalg.norm(w)
        if bt<1e-12: break
        b.append(bt); qp=q; q=w/bt
    T=np.diag(a)+np.diag(b[:len(a)-1],1)+np.diag(b[:len(a)-1],-1); e,U=np.linalg.eigh(T); return e, nrm**2*U[0]**2
def data(N,K=300):
    b=4*N; L=b/2; mv,M=setup(N); n=2**N
    E,V=sl.eigsh(sl.LinearOperator((n,n),matvec=mv,dtype=float),k=4,which='SA',tol=1e-13); o=np.argsort(E); E=E[o]; V=V[:,o]
    p=np.exp(-b*(E-E[0])); p/=p.sum(); d=[]; P=[]
    for m in range(4):
        if p[m]<1e-14: continue
        e,w=measure(mv,M*V[:,m],K); d+=list(e-E[m]); P+=list(p[m]*w)
    d=np.array(d); P=np.array(P); keep=P>1e-18*P.max(); d=d[keep]; P=P[keep]; r=[]
    for k in range(NPOW):
        x=d*L; t=np.exp(-x)*sum(x**j/math.factorial(j) for j in range(k+1)); r.append((P*(1-t)/d**(k+1)).sum())
    for j in range(1,NCOS+1):
        w=2*np.pi*j/b; r.append((P*d/(d*d+w*w)).sum())
    r+=[(P*np.exp(-L*l/NGRID*d)).sum() for l in range(NGRID+1)]
    return np.array(r), E[1]-E[0], p[:2], K
OUT = {}; Ns = [int(a) for a in sys.argv[1:]] or [8, 12, 16, 20]
for N in Ns:
    g = tfim_gap(N, 1, 1)
    for K in (150, 300):
        r, gap, p, _ = data(N, K); e = estimates(r, 4*N)
        print(N, "Lanczos steps", K, f"gap {gap:.6f} (free fermions {g:.6f}) p0, p1 {p[0]:.6f} {p[1]:.6f} | estimate/gap:", " ".join(f"{k} {e[k]/g:.5f}" for k in ("R0", "R1", "R2", "M2", "M4", "W1")), flush=True)
    OUT[N] = {"data": list(r), "estimate_over_gap": {k: e[k]/g for k in e}}
    if N == 16:
        d, ed, _ = analyse("crit16_b64", 16, 64, "M"); pl = (d-r)/ed
        OUT["pulls_16"] = [float(np.sqrt((pl**2).mean())), float(abs(pl).max()), len(pl)]; print("16 spins, sampler against exact: rms, max, n", OUT["pulls_16"])
json.dump(OUT, open(os.path.join(R, "summary_critical_exact.json"), "w"), indent=1)
