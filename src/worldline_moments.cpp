// Moments of the thermal correlator for H = -J sum_<ij> Z_i Z_j - h sum_i Z_i - G sum_i X_i on a ring or a
// periodic square lattice. Closed PMR walks are drawn with the single-site worldline heat bath of
// itay-hen/pmr-multipoint-correlators (manyspin.c), extended here to arbitrary neighbour lists. Event times
// only order the walk; the estimators of moment_kernel.hpp have them integrated out exactly.
// Compiled with -DCLUSTER (binary cluster_moments), one sweep is instead one continuous-time cluster update,
// which requires h = 0 and is the sampler used at the critical point.
//
// usage: worldline_moments geometry(c|s) size beta J h G bins per_bin sweeps therm seed cuts event(0|1)
// One line per bin: <q> <E_diag> <M> <M^2>, then four blocks of NW integrals over [0,beta/2] and NGRID+1
// correlator values: walk estimator for (a) O = M = sum_i Z_i and (b) the site average of O = Z_i, averaged over
// `cuts` equally spaced cuts of the closed walk; then the event-time estimator for (a) and (b).
#include "event_moments.hpp"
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
// Continuous-time Swendsen-Wang update for h = 0 (Rieger and Kawashima): every worldline is cut at its kinks and at
// additional Poisson times of rate G; segments of neighbouring sites are joined with probability 1-exp(-2 J d) over
// each interval of length d on which they are parallel; every cluster is then assigned a random orientation.
static std::vector<int> par; static int find(int x){ while(par[x]!=x){ par[x]=par[par[x]]; x=par[x]; } return x; }
static void cluster(){
  static std::vector<std::vector<double>> c; static std::vector<std::vector<int>> sp; static std::vector<int> off; c.resize(N); sp.resize(N); off.resize(N+1);
  static std::vector<std::pair<double,int>> m;
  for(int i=0;i<N;i++){ m.clear(); for(double t:kt[i]) m.push_back({t,1}); for(int k=pois(beta*G);k>0;k--) m.push_back({beta*U(),0});
    std::sort(m.begin(),m.end()); int n=m.size(); c[i].resize(n); sp[i].assign(std::max(n,1),s0[i]); int s=s0[i];
    for(int k=0;k<n;k++){ c[i][k]=m[k].first; if(m[k].second) s=-s; sp[i][k]=s; }      // segment k follows cut k; the last one wraps
    off[i+1]=off[i]+std::max(n,1); }
  par.resize(off[N]); for(int x=0;x<off[N];x++) par[x]=x;
  int nd = nb[0].size()/2;
  for(int i=0;i<N;i++) for(int d=0;d<nd;d++){ int j=nb[i][2*d]; const std::vector<double> &a=c[i], &b=c[j]; int na=a.size(), nc=b.size();
    int ka=na?na-1:0, kb=nc?nc-1:0, ia=0, ib=0; double p=0;                                  // segments at t = 0
    for(;;){ double ta=ia<na?a[ia]:beta, tb=ib<nc?b[ib]:beta, t=std::min(ta,tb);
      if(sp[i][ka]==sp[j][kb] && U()<-std::expm1(-2*J*(t-p))){ int x=find(off[i]+ka), y=find(off[j]+kb); if(x!=y) par[x]=y; }
      if(t>=beta) break; p=t; if(ta<=tb) ka=ia++; else kb=ib++; } }
  static std::vector<signed char> val; val.assign(off[N],0);
  for(int i=0;i<N;i++){ int n=c[i].size(), ns=std::max(n,1);
    for(int k=0;k<ns;k++){ int r=find(off[i]+k); if(!val[r]) val[r]=U()<.5?1:-1; sp[i][k]=val[r]; }
    s0[i]=sp[i][ns-1]; kt[i].clear(); for(int k=0;k<n;k++) if(sp[i][k]!=sp[i][(k+n-1)%n]) kt[i].push_back(c[i][k]); }
}
#ifdef CLUSTER
static void sweep(){ if(h!=0){ fprintf(stderr,"the cluster update requires h = 0\n"); exit(1); } cluster(); }
#else
static void sweep(){ for(int i=0;i<N;i++) site(i); }
#endif
static double now(){struct timespec t;clock_gettime(CLOCK_PROCESS_CPUTIME_ID,&t);return t.tv_sec+1e-9*t.tv_nsec;}

int main(int argc,char**a){
  if(argc!=14){ fprintf(stderr,"see the header for usage\n"); return 1; }
  char g=a[1][0]; int L=atoi(a[2]); beta=atof(a[3]); J=atof(a[4]); h=atof(a[5]); G=atof(a[6]);
  int bins=atoi(a[7]), per=atoi(a[8]), sweeps=atoi(a[9]), therm=atoi(a[10]); seed(strtoull(a[11],0,10)); int cuts=atoi(a[12]), evt=atoi(a[13]);
  N = g=='s' ? L*L : L; nb.resize(N); s0.resize(N); kt.resize(N);
  for(int i=0;i<N;i++){ s0[i] = U()<.5?1:-1;
    if(g=='c') nb[i] = {(i+1)%N,(i+N-1)%N};
    else { int x=i%L,y=i/L; nb[i] = {(x+1)%L+L*y,(x+L-1)%L+L*y,x+L*((y+1)%L),x+L*((y+L-1)%L)}; } }
  for(int s=0;s<therm;s++) sweep();
  MomentKernel K; const int R = NW+NGRID+1; std::vector<double> E, oa, ob; std::vector<std::pair<double,int>> ev; std::vector<int> s(N), z0(N);
  double tw=0, te=0, tsamp=0;
  for(int B=0;B<bins;B++){ std::vector<double> acc(4+4*R,0.0);
    for(int it=0;it<per;it++){ double T0=now();
      for(int w=0;w<sweeps;w++) sweep();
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
        event_time(t,jump,M0,&acc[4+2*R],1.0,beta);
        for(int i=0;i<N;i++){ int n=kt[i].size(); jump.resize(n); for(int k=0;k<n;k++) jump[k]=(k&1)?2*s0[i]:-2*s0[i]; event_time(kt[i],jump,s0[i],&acc[4+3*R],1.0/N,beta); } }
      te+=now()-T2; }
    for(size_t k=0;k<acc.size();k++) printf("%.12g ",acc[k]/per); printf("\n"); fflush(stdout); }
  double nn=double(bins)*per; fprintf(stderr,"ms per walk: sampling %.4g, walk estimator (%d cuts) %.4g, event-time estimator %.4g\n",1e3*tsamp/nn,cuts,1e3*tw/nn,1e3*te/nn);
}
