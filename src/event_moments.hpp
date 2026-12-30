// Moments from sampled event times, and exact sampling of these times for a given closed PMR walk.
#pragma once
#include "moment_kernel.hpp"
// (1/beta) int_0^beta dt int_0^{beta/2} dtau f(tau) m(t) m(t+tau) for the piecewise-constant periodic function m
// with jumps a_k at t_k and m(0) = m0, in closed form through the double antiderivative W2 of the weight f.
static void event_time(const std::vector<double>& t,const std::vector<double>& a,double m0,double* acc,double scale,double beta){
  int n=t.size(); double L=0.5*beta, sq=0, p=0, m=m0; std::vector<double> after(n);
  for(int k=0;k<n;k++){ sq+=m*m*(t[k]-p); p=t[k]; m+=a[k]; after[k]=m; } sq+=m*m*(beta-p);
  double S[NPOW]={0}, W1[NPOW], WL[NPOW], WB[NPOW]; double f=1;
  for(int k=0;k<NPOW;k++){ f*=L/(k+1); W1[k]=f; WL[k]=f*L/(k+2); WB[k]=WL[k]+W1[k]*L; }
  // jumps with u = (t_j - t_i) mod beta < L are summed directly; beyond L, W2 is linear and prefix sums suffice
  static_assert(NPOW==4,"the unrolled loop below assumes four power weights");
  std::vector<double> A0(n+1,0.0), A1(n+1,0.0); for(int i=0;i<n;i++){ A0[i+1]=A0[i]+a[i]; A1[i+1]=A1[i]+a[i]*t[i]; }
  const double *T=t.data(), *Q=a.data(); int lo=0, hi=0;
  const int BK=std::max(16,(int)std::sqrt(1.5*n)); int nblk=n/BK; std::vector<double> cen(nblk), mom(6*nblk,0.0);
  for(int b=0;b<nblk;b++){ cen[b]=0.5*(T[b*BK]+T[b*BK+BK-1]); for(int i=b*BK;i<b*BK+BK;i++){ double y=cen[b]-T[i], v=Q[i]; for(int r=0;r<6;r++){ mom[6*b+r]+=v; v*=y/(r+1); } } }
  for(int j=0;j<n;j++){ double s0_=0,s1_=0,s2_=0,s3_=0;
    auto one=[&](int i,double tj){ double u=tj-T[i], v=0.5*u*u*Q[i]; s0_+=v; v*=u*(1./3); s1_+=v; v*=u*0.25; s2_+=v; v*=u*0.2; s3_+=v; };
    // whole blocks of BK consecutive jumps enter through their moments about the block centre, (x+y)^p/p! = sum_r x^(p-r)/(p-r)! y^r/r!
    auto near=[&](int from,int to,double tj){ int i=from; while(i<to && i%BK) one(i++,tj);
      for(;i+BK<=to;i+=BK){ const double* m=&mom[6*(i/BK)]; double x=tj-cen[i/BK], xp[6]; xp[0]=1; for(int r=1;r<6;r++) xp[r]=xp[r-1]*x/r;
        s0_+=xp[2]*m[0]+xp[1]*m[1]+m[2]; s1_+=xp[3]*m[0]+xp[2]*m[1]+xp[1]*m[2]+m[3]; s2_+=xp[4]*m[0]+xp[3]*m[1]+xp[2]*m[2]+xp[1]*m[3]+m[4];
        s3_+=xp[5]*m[0]+xp[4]*m[1]+xp[3]*m[2]+xp[2]*m[3]+xp[1]*m[4]+m[5]; }
      while(i<to) one(i++,tj); };
    auto far=[&](int from,int to,double tj){ double c0=A0[to]-A0[from], c1=tj*c0-(A1[to]-A1[from])-L*c0;
      s0_+=WL[0]*c0+W1[0]*c1; s1_+=WL[1]*c0+W1[1]*c1; s2_+=WL[2]*c0+W1[2]*c1; s3_+=WL[3]*c0+W1[3]*c1; };
    while(t[j]-t[lo]>=L) lo++;                      // i in [lo,j): near;  [0,lo): far
    hi=std::max(hi,j+1); while(hi<n && t[j]+beta-t[hi]>=L) hi++;   // i in (j,hi): far;  [hi,n): near (wrapped)
    near(lo,j,t[j]); far(0,lo,t[j]); far(j+1,hi,t[j]+beta); near(hi,n,t[j]+beta);
    double in[NPOW]={s0_,s1_,s2_,s3_};
    for(int k=0;k<NPOW;k++) S[k]+=a[j]*(WB[k]*after[j]+in[k]); }
  for(int k=0;k<NPOW;k++) acc[k]+=scale*(W1[k]*sq-S[k])/beta;
  for(int j=1;j<=NCOS;j++){ double w=2*M_PI*j/beta, c=0, d=0; for(int k=0;k<n;k++){ c+=a[k]*std::cos(w*t[k]); d+=a[k]*std::sin(w*t[k]); }
    acc[NPOW+j-1]+=scale*0.5*(c*c+d*d)/(w*w*beta); }
  for(int l=0;l<=NGRID;l++){ double tau=L*l/NGRID, x=m0, y=m0, s=0, pos=0; int i=0, e=0; while(e<n && t[e]<tau) y+=a[e++];
    int left=n, wrap=0; if(e==n){ e=0; wrap=1; } int cnt=0;                    // merge the jumps of m(t) and m(t+tau)
    while(true){ double ni = i<n ? t[i] : beta, ne = (left && cnt<n) ? t[e]+wrap*beta-tau : beta; double nx=std::min(std::min(ni,ne),beta);
      s+=x*y*(nx-pos); pos=nx; if(nx>=beta) break;
      if(ni<=ne) x+=a[i++]; else { y+=a[e++]; cnt++; if(e==n){ e=0; wrap++; } } }
    acc[NW+l]+=scale*s/beta; }
}

// Draws the times 0 < t_1 < ... < t_q < beta of the steps of a walk with energies E_0..E_q from their conditional
// density, proportional to exp(-sum_j E_j (t_{j+1}-t_j)), by uniformization: with Lambda = max E, K extra events are
// placed with weight prod_j (Lambda-E_j)^{v_j} beta^{q+K}/(q+K)!, v_j being their number between steps j and j+1. The
// sums over v are complete homogeneous polynomials, h_k(d_0..d_j) = h_k(d_0..d_{j-1}) + d_j h_{k-1}(d_0..d_j).
template<class Uniform> void draw_times(int q,const double* E,double beta,Uniform U,std::vector<double>& t){
  static std::vector<double> G, u, lw; t.resize(q); if(!q) return;
  double Em=*std::max_element(E,E+q+1), D=Em-*std::min_element(E,E+q+1); int Kmax = D>0 ? int(beta*D+12*std::sqrt(beta*D)+40) : 0, W=Kmax+1;
  G.assign((q+1)*W,0.0);
  for(int j=0;j<=q;j++){ double d = D>0 ? (Em-E[j])/D : 0; double *g=&G[j*W]; g[0]=1; for(int k=1;k<W;k++) g[k]=(j?g[k-W]:0.0)+d*g[k-1]; }
  lw.resize(W); double mx=-1e300; for(int k=0;k<W;k++){ double g=G[q*W+k]; lw[k]= g>0 ? std::log(g)+(k?k*std::log(beta*D):0.0)-std::lgamma(q+k+1.0) : -1e300; mx=std::max(mx,lw[k]); }
  double tot=0; for(double& x:lw){ x=std::exp(x-mx); tot+=x; } double r=U()*tot; int K=0; while(K<Kmax && (r-=lw[K])>0) K++;
  u.resize(q+K); for(double& x:u) x=beta*U(); std::sort(u.begin(),u.end());
  int j=q,k=K; for(int e=q+K-1;e>=0;e--){ double *g=&G[j*W]; double d = D>0 ? (Em-E[j])/D : 0;
    if(j==0 || (k>0 && U()*g[k]<d*g[k-1])) k--; else { t[--j]=u[e]; } }
}
