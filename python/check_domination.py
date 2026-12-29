# Test of the domination by the magnetization (Appendix B): C_f(tau) <= c^2 C_M(tau) in ground states of random ferromagnets.
import numpy as np; rng=np.random.default_rng(0); worst=0; cnt=0; vis=0
for trial in range(60):
    N=5;n=32;s=np.arange(n);z=1-2.*((s[:,None]>>np.arange(N))&1); J=np.triu(rng.random((N,N))*(rng.random((N,N))<.6),1); G=rng.uniform(.3,2,N); h=rng.choice([0,.3])*rng.normal(size=N)
    H=np.diag(-np.einsum('ki,ij,kj->k',z,J,z)-z@h)
    for i in range(N): H[s,s^(1<<i)]-=G[i]
    E,V=np.linalg.eigh(H); w=E-E[0]; g=V[:,0]
    m=((V.T@(z.sum(1)*g))**2)[1:]; vis+= w[1:][m>1e-12].min()-w[1]<1e-9 or np.isclose(w[1:][m>1e-12].min(),w[1])
    for _ in range(20):
        f=rng.normal(size=n) if _ else V[:,1]/g; c=np.array([np.abs(f-f[s^(1<<i)]).max()/2 for i in range(N)]); a=(V.T@(f*g))**2; b=(V.T@(c.max()*z.sum(1)*g))**2
        for t in (0,.3,1,3,10): x=(a*np.exp(-w*t))[1:].sum(); y=(b*np.exp(-w*t))[1:].sum(); worst=max(worst,x/y); cnt+=1
print('largest ratio',worst,'of',cnt,'; first excited state visible to M in',vis,'of 60')
assert worst<1+1e-9 and vis==60
