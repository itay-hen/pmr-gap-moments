// Moments of the thermal correlator for H = -J sum_<ij> Z_i Z_j - h sum_i Z_i - G sum_i X_i on a ring or a
// periodic square lattice. Closed PMR walks are drawn with the single-site worldline heat bath of
// itay-hen/pmr-multipoint-correlators (manyspin.c), extended here to arbitrary neighbour lists. Event times
// only order the walk; the estimators of moment_kernel.hpp have them integrated out exactly.
//
// usage: worldline_moments geometry(c|s) size beta J h G bins per_bin sweeps therm seed cuts event(0|1)
// One line per bin: <q> <E_diag> <M> <M^2>, then four blocks of NW integrals over [0,beta/2] and NGRID+1
// correlator values: walk estimator for (a) O = M = sum_i Z_i and (b) the site average of O = Z_i, averaged over
// `cuts` equally spaced cuts of the closed walk; then the event-time estimator for (a) and (b).
#include "moment_kernel.hpp"
#include <cstring>
#include <cstdint>
#include <ctime>
static uint64_t S[4];
static uint64_t rotl(uint64_t x,int k){return(x<<k)|(x>>(64-k));}
static uint64_t nxt(){uint64_t r=rotl(S[1]*5,7)*9,t=S[1]<<17;S[2]^=S[0];S[3]^=S[1];S[1]^=S[2];S[0]^=S[3];S[2]^=t;S[3]=rotl(S[3],45);return r;}
static double U(){return((nxt()>>11)+0.5)*0x1p-53;}
static void seed(uint64_t s){for(int i=0;i<4;i++){s+=0x9e3779b97f4a7c15ULL;uint64_t z=s;z=(z^(z>>30))*0xbf58476d1ce4e5b9ULL;z=(z^(z>>27))*0x94d049bb133111ebULL;S[i]=z^(z>>31);}}
static int pois(double m){double L=0;int k=0;for(;;){L-=std::log(U());if(L>m)return k;k++;}}
static int N; static double J,h,G,beta;
static std::vector<std::vector<int>> nb; static std::vector<int> s0; static std::vector<std::vector<double>> kt;

static void site(int i){                    // heat bath of the whole worldline of spin i
  static std::vector<double> c, F; static std::vector<int> sp; c = kt[i];
  for(int m = pois(beta*G); m > 0; m--) c.push_back(beta*U());
  std::sort(c.begin(), c.end()); int n = c.size(); F.assign(n+1, 0.0); c.push_back(beta);
  for(int k=0;k<=n;k++) F[k] = h*c[k];
  for(int j : nb[i]){ int s = s0[j]; double a = 0, p = 0; size_t e = 0; const std::vector<double>& t = kt[j];
    for(int k=0;k<=n;k++){ while(e<t.size() && t[e]<c[k]){ a += s*(t[e]-p); p = t[e]; s = -s; e++; } F[k] += J*(a + s*(c[k]-p)); } }
  double tot = F[n];
  if(n==0){ s0[i] = U() < 1/(1+std::exp(-2*tot)) ? 1 : -1; kt[i].clear(); return; }
  sp.resize(n);
  for(int k=0;k<n;k++){ double f = k ? F[k]-F[k-1] : F[0]+tot-F[n-1]; sp[k] = U() < 1/(1+std::exp(-2*f)) ? 1 : -1; }
  s0[i] = sp[0]; kt[i].clear(); for(int k=0;k<n;k++) if(sp[(k+1)%n]!=sp[k]) kt[i].push_back(c[k]);
}
static double now(){struct timespec t;clock_gettime(CLOCK_PROCESS_CPUTIME_ID,&t);return t.tv_sec+1e-9*t.tv_nsec;}

// (1/beta) int_0^beta dt int_0^{beta/2} dtau f(tau) m(t) m(t+tau) for the piecewise-constant periodic function m
// with jumps a_k at t_k and m(0) = m0, in closed form through the double antiderivative W2 of the weight f.
static void event_time(const std::vector<double>& t,const std::vector<double>& a,double m0,double* acc,double scale){
  int n=t.size(); double L=0.5*beta, sq=0, p=0, m=m0; std::vector<double> after(n);
  for(int k=0;k<n;k++){ sq+=m*m*(t[k]-p); p=t[k]; m+=a[k]; after[k]=m; } sq+=m*m*(beta-p);
  double S[NPOW]={0}, W1[NPOW], WL[NPOW], WB[NPOW]; double f=1;
  for(int k=0;k<NPOW;k++){ f*=L/(k+1); W1[k]=f; WL[k]=f*L/(k+2); WB[k]=WL[k]+W1[k]*L; }
  // jumps with u = (t_j - t_i) mod beta < L are summed directly; beyond L, W2 is linear and prefix sums suffice
  static_assert(NPOW==4,"the unrolled loop below assumes four power weights");
  std::vector<double> A0(n+1,0.0), A1(n+1,0.0); for(int i=0;i<n;i++){ A0[i+1]=A0[i]+a[i]; A1[i+1]=A1[i]+a[i]*t[i]; }
  const double *T=t.data(), *Q=a.data(); int lo=0, hi=0;
  for(int j=0;j<n;j++){ double s0_=0,s1_=0,s2_=0,s3_=0;
    auto near=[&](int from,int to,double tj){ for(int i=from;i<to;i++){ double u=tj-T[i], v=0.5*u*u*Q[i]; s0_+=v; v*=u*(1./3); s1_+=v; v*=u*0.25; s2_+=v; v*=u*0.2; s3_+=v; } };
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
int main(int argc,char**a){
  if(argc!=14){ fprintf(stderr,"see the header for usage\n"); return 1; }
  char g=a[1][0]; int L=atoi(a[2]); beta=atof(a[3]); J=atof(a[4]); h=atof(a[5]); G=atof(a[6]);
  int bins=atoi(a[7]), per=atoi(a[8]), sweeps=atoi(a[9]), therm=atoi(a[10]); seed(strtoull(a[11],0,10)); int cuts=atoi(a[12]), evt=atoi(a[13]);
  N = g=='s' ? L*L : L; nb.resize(N); s0.resize(N); kt.resize(N);
  for(int i=0;i<N;i++){ s0[i] = U()<.5?1:-1;
    if(g=='c') nb[i] = {(i+1)%N,(i+N-1)%N};
    else { int x=i%L,y=i/L; nb[i] = {(x+1)%L+L*y,(x+L-1)%L+L*y,x+L*((y+1)%L),x+L*((y+L-1)%L)}; } }
  for(int s=0;s<therm;s++) for(int i=0;i<N;i++) site(i);
  MomentKernel K; const int R = NW+NGRID+1; std::vector<double> E, oa, ob; std::vector<std::pair<double,int>> ev; std::vector<int> s(N), z0(N);
  double tw=0, te=0, tsamp=0;
  for(int B=0;B<bins;B++){ std::vector<double> acc(4+4*R,0.0);
    for(int it=0;it<per;it++){ double T0=now();
      for(int w=0;w<sweeps;w++) for(int i=0;i<N;i++) site(i);
      ev.clear(); for(int i=0;i<N;i++) for(double t:kt[i]) ev.push_back({t,i}); std::sort(ev.begin(),ev.end()); int q=ev.size();
      double T1=now(); tsamp+=T1-T0;
      s = s0; double en0=0, en; int M0=0, M; for(int i=0;i<N;i++){ for(int j:nb[i]) en0 -= 0.5*J*s[i]*s[j]; en0 -= h*s[i]; M0 += s[i]; }
      auto flip=[&](int i){ double f=h; for(int j:nb[i]) f+=J*s[j]; en+=2*s[i]*f; M-=2*s[i]; s[i]=-s[i]; };
      en=en0; M=M0; double mt=0, et=0, m2=0, p=0;
      for(int k=0;k<=q;k++){ double t=k<q?ev[k].first:beta; mt+=M*(t-p); m2+=double(M)*M*(t-p); et+=en*(t-p); p=t; if(k<q) flip(ev[k].second); }
      acc[0]+=q; acc[1]+=et/beta; acc[2]+=mt/beta; acc[3]+=m2/beta;
      if(cuts>0){ E.resize(q+1); oa.resize(q+1); ob.resize(q+1); double u=U(); s=s0; en=en0; M=M0; int pos=0;
        for(int r=0;r<cuts;r++){ double tc=beta*(r+u)/cuts; while(pos<q && ev[pos].first<tc) flip(ev[pos++].second);
          std::vector<int> save=s; double esave=en; int Msave=M, ov=N; z0=s;
          for(int k=0;k<=q;k++){ E[k]=en; oa[k]=M; ob[k]=double(ov)/N; if(k<q){ int i=ev[(pos+k)%q].second; ov-=2*s[i]*z0[i]; flip(i); } }
          s=save; en=esave; M=Msave;
          double out[2*NW], corr[2*(NGRID+1)]; const double* obs[2]={oa.data(),ob.data()}; double o0[2]={oa[0],1.0};
          K.evaluate(q,E.data(),beta,2,obs,o0,out,corr);
          for(int m=0;m<2;m++){ for(int w=0;w<NW;w++) acc[4+m*R+w]+=out[m*NW+w]/cuts; for(int l=0;l<=NGRID;l++) acc[4+m*R+NW+l]+=corr[m*(NGRID+1)+l]/cuts; } } }
      double T2=now(); tw+=T2-T1;
      if(evt){ std::vector<double> t(q), jump(q); s=s0; for(int k=0;k<q;k++){ t[k]=ev[k].first; int i=ev[k].second; jump[k]=-2*s[i]; s[i]=-s[i]; }
        event_time(t,jump,M0,&acc[4+2*R],1.0);
        for(int i=0;i<N;i++){ int n=kt[i].size(); jump.resize(n); for(int k=0;k<n;k++) jump[k]=(k&1)?2*s0[i]:-2*s0[i]; event_time(kt[i],jump,s0[i],&acc[4+3*R],1.0/N); } }
      te+=now()-T2; }
    for(size_t k=0;k<acc.size();k++) printf("%.12g ",acc[k]/per); printf("\n"); fflush(stdout); }
  double nn=double(bins)*per; fprintf(stderr,"ms per walk: sampling %.4g, walk estimator (%d cuts) %.4g, event-time estimator %.4g\n",1e3*tsamp/nn,cuts,1e3*tw/nn,1e3*te/nn);
}
