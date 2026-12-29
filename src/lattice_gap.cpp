// Exact lowest levels of H = -sum_<ij> Z_i Z_j - G sum_i X_i on a periodic L x L lattice (L = 3..6) by Lanczos in the
// fully symmetric sector (translations, rotations, reflections) of either spin-flip parity.
// usage: lattice_gap L G[,G2,...] steps threads indexfile
// Spin configurations are represented by the smallest of their 16 L^2 images under the lattice symmetries and the
// global flip. With psi(s) = +-psi(image of s), it suffices to store psi on these representatives; inner products
// carry the orbit sizes as weights. The representatives reached by single flips are tabulated once in indexfile.
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <cmath>
#include <vector>
#include <thread>
#include <atomic>
#include <algorithm>
#include <functional>
#include <ctime>
#include <sys/mman.h>
#include <fcntl.h>
#include <unistd.h>
typedef uint64_t u64; typedef uint32_t u32; typedef uint8_t u8;
static int L, N, NT, W; static u8 T[12][64], Mn[64]; static std::vector<u8> best[64];
static double t0; static double now(){ timespec t; clock_gettime(CLOCK_MONOTONIC,&t); return t.tv_sec+1e-9*t.tv_nsec; }
static void tables(){ W=1<<L;
  for(int r=0;r<W;r++){ Mn[r]=255; for(int c=0;c<2*L;c++){ int v=0; for(int b=0;b<L;b++) if(r>>b&1){ int d = c<L ? (b+c)%L : (2*L-1-b+c)%L; v|=1<<d; } T[c][r]=v; Mn[r]=std::min<int>(Mn[r],v); }
    for(int c=0;c<2*L;c++) if(T[c][r]==Mn[r]) best[r].push_back(c); } }
struct Canon { u64 s; int plain, flipped; };       // smallest image; number of symmetries reaching it without / with global flip
static Canon canon(u64 s){
  u8 A[4][6]; const int m=W-1; for(int x=0;x<L;x++){ A[0][x]=s>>(L*(L-1-x))&m; A[1][x]=0; }
  for(int x=0;x<L;x++) for(int y=0;y<L;y++) A[1][y] |= (A[0][x]>>y&1)<<x;
  int mn=255; for(int x=0;x<L;x++){ A[2][x]=A[0][x]^m; A[3][x]=A[1][x]^m; } for(int k=0;k<4;k++) for(int x=0;x<L;x++) mn=std::min<int>(mn,Mn[A[k][x]]);
  Canon c; c.s=~0ull; c.plain=c.flipped=0;
  for(int k=0;k<4;k++) for(int x=0;x<L;x++) if(Mn[A[k][x]]==mn) for(u8 t:best[A[k][x]]) for(int d=1;d<=L-1;d+=L-2){
    u64 v=mn; int y=x; for(int i=1;i<L;i++){ y+=d; if(y>=L) y-=L; v=v<<L|T[t][A[k][y]]; }
    if(v<c.s){ c.s=v; c.plain=c.flipped=0; } if(v==c.s) (k<2?c.plain:c.flipped)++; }
  return c; }
static void parallel(u64 n,u64 chunk,const std::function<void(u64,u64)>& f){ std::atomic<u64> p(0); std::vector<std::thread> th;
  for(int i=0;i<NT;i++) th.emplace_back([&]{ for(;;){ u64 a=p.fetch_add(chunk); if(a>=n) break; f(a,std::min(n,a+chunk)); } }); for(auto& x:th) x.join(); }
int main(int argc,char** a){
  if(argc!=6) return 1; L=atoi(a[1]); N=L*L; std::vector<double> Gs; for(char* p=a[2];*p;){ Gs.push_back(strtod(p,&p)); if(*p==',') p++; } int steps=atoi(a[3]); NT=atoi(a[4]); t0=now(); tables();
  // ---- representatives, enumerated by their first two rows
  std::vector<std::vector<u64>> part(1<<(2*L)); const int m=W-1;
  parallel(part.size(),1,[&](u64 p,u64){ int r0=p>>L, r1=p&m; auto ok=[&](int r){ return Mn[r]>=r0 && Mn[r^m]>=r0; }; if(Mn[r0]!=r0||!ok(r0)||!ok(r1)) return;
    std::vector<u64> cur={p}; for(int i=2;i<L-1;i++){ std::vector<u64> nx; for(u64 q:cur) for(int r=0;r<W;r++) if(ok(r)) nx.push_back(q<<L|r); cur.swap(nx); }
    if(L>2) for(u64 q:cur) for(int r=0;r<W;r++) if(ok(r)){ u64 s=q<<L|r; if(canon(s).s==s) part[p].push_back(s); } });
  std::vector<u64> rep; { u64 n=0; for(auto& v:part) n+=v.size(); rep.reserve(n); for(auto& v:part){ rep.insert(rep.end(),v.begin(),v.end()); std::vector<u64>().swap(v); } }
  const u64 n=rep.size(); std::vector<uint16_t> we(n), wo(n); std::vector<signed char> bond(n);
  parallel(n,1<<14,[&](u64 b,u64 e){ for(u64 i=b;i<e;i++){ Canon c=canon(rep[i]); int st=c.plain+c.flipped; we[i]=16*N/st; wo[i]=c.flipped?0:we[i]; u64 s=rep[i]; int E=0;
    for(int x=0;x<L;x++) for(int y=0;y<L;y++){ int z=s>>(x*L+y)&1; E += (z==(int)(s>>(((x+1)%L)*L+y)&1))?-1:1; E += (z==(int)(s>>(x*L+(y+1)%L)&1))?-1:1; } bond[i]=E; } });
  u64 no=0, te=0, to=0; for(u64 i=0;i<n;i++){ no+=wo[i]>0; te+=we[i]; to+=wo[i]; }
  printf("L %d  symmetric states: even %llu odd %llu  orbit sizes sum to %llu = 2^%d, odd %llu  [%.0f s]\n",L,(unsigned long long)n,(unsigned long long)no,(unsigned long long)te,N,(unsigned long long)to,now()-t0); fflush(stdout);
  if(te!=1ull<<N) return 2;
  // ---- index: prefix table over s >> sh, then a search within the bucket
  const int sh=8; std::vector<u32> pre((rep.back()>>sh)+2,0); for(u64 i=0;i<n;i++) pre[(rep[i]>>sh)+1]++; for(size_t i=1;i<pre.size();i++) pre[i]+=pre[i-1];
  auto rank=[&](u64 s)->u64{ u64 k=s>>sh; auto p=std::lower_bound(rep.begin()+pre[k],rep.begin()+pre[k+1],s); return p-rep.begin(); };
  const size_t bytes=n*N*4; int fd=open(a[5],O_RDWR|O_CREAT|O_TRUNC,0600); if(fd<0||ftruncate(fd,bytes)){ perror("index file"); return 3; }
  u32* idx=(u32*)mmap(0,bytes,PROT_READ|PROT_WRITE,MAP_SHARED,fd,0); if(idx==MAP_FAILED){ perror("mmap"); return 3; } unlink(a[5]);
  std::atomic<u64> bad(0), done(0);
  parallel(n,1<<16,[&](u64 b,u64 e){ for(u64 i=b;i<e;i++) for(int k=0;k<N;k++){ Canon c=canon(rep[i]^(1ull<<k)); u64 j=rank(c.s); if(j>=n||rep[j]!=c.s) bad++; idx[i*N+k]=(u32)j | (c.plain?0u:1u<<31); }
    u64 d=done+=e-b; if(d*10/n!=(d-(e-b))*10/n){ printf("  index %.0f%% [%.0f s]\n",100.*d/n,now()-t0); fflush(stdout); } });
  if(bad){ printf("%llu images not found\n",(unsigned long long)bad); return 4; }
  std::vector<u64>().swap(rep); std::vector<u32>().swap(pre);
  // ---- Lanczos (three-term recurrence); converged extremal levels are unaffected by the loss of orthogonality
  for(double G:Gs){ double E0=0; printf("G = %.12g\n",G);
  for(int odd=0;odd<2;odd++){ const std::vector<uint16_t>& w = odd?wo:we; std::vector<double> v(n), u(n,0.0), al, be; const u32 SG=1u<<31;
    auto dot=[&](const std::vector<double>& x,const std::vector<double>& y){ const u64 ch=1<<18; std::vector<double> s((n+ch-1)/ch); parallel(n,ch,[&](u64 b,u64 e){ double q=0; for(u64 i=b;i<e;i++) q+=w[i]*x[i]*y[i]; s[b/ch]=q; }); double q=0; for(double z:s) q+=z; return q; };
    // start: random positive numbers with larger weight on aligned configurations
    parallel(n,1<<18,[&](u64 b,u64 e){ for(u64 i=b;i<e;i++){ u64 z=(i+1)*0x9E3779B97F4A7C15ull; z^=z>>31; z*=0xBF58476D1CE4E5B9ull; z^=z>>29; double r=(z>>11)*0x1p-53; v[i]= w[i]? std::exp(-0.15*bond[i])*(0.5+r) : 0; } });
    double nb=std::sqrt(dot(v,v)); for(double& x:v) x/=nb; double beta=0;
    for(int k=0;k<steps;k++){                       // u <- H v - beta u ; alpha ; swap
      parallel(n,1<<15,[&](u64 b,u64 e){ for(u64 i=b;i<e;i++){ if(!w[i]){ u[i]=0; continue; } double s=0; const u32* q=idx+i*N;
        if(odd) for(int j=0;j<N;j++){ double x=v[q[j]&~SG]; s += q[j]&SG ? -x : x; } else for(int j=0;j<N;j++) s+=v[q[j]&~SG];
        u[i]=bond[i]*v[i]-G*s-beta*u[i]; } });
      double A=dot(u,v); parallel(n,1<<18,[&](u64 b,u64 e){ for(u64 i=b;i<e;i++) u[i]-=A*v[i]; }); al.push_back(A); beta=std::sqrt(dot(u,u)); be.push_back(beta);
      if(beta<1e-10*N){ printf("  invariant subspace at step %d\n",k+1); }
      // Ritz values by bisection, residual from the last component of the eigenvector of the tridiagonal matrix
      if((k+1)%10==0||k==steps-1||beta<1e-10*N){ int K=al.size(); auto count=[&](double x){ int c=0; double d=1; for(int i=0;i<K;i++){ d=al[i]-x-(i?be[i-1]*be[i-1]/d:0); if(d==0) d=1e-300; if(d<0) c++; } return c; };
        double ev[2]; for(int l=0;l<2&&l<K;l++){ double lo=-(2.0*N+G*N)-1,hi=-lo; for(int it=0;it<100;it++){ double mid=.5*(lo+hi); (count(mid)>l?hi:lo)=mid; } ev[l]=.5*(lo+hi); }
        // backward recurrence for the lowest vector: y_K-1 = 1, stable since the components grow toward the start
        double y=1,yp=0,nn=1; for(int i=K-1;i>0;i--){ double z=(-(al[i]-ev[0])*y-(i<K-1?be[i]*yp:0))/be[i-1]; yp=y; y=z; nn+=z*z; if(nn>1e200){ nn*=1e-200; y*=1e-100; yp*=1e-100; } }
        double res = nn<1e199 ? beta/std::sqrt(nn) : 0;
        printf("  %s step %d  E %.12f  residual %.1e  next Ritz value %.8f",odd?"odd ":"even",K,ev[0],res,K>1?ev[1]:0.); if(odd) printf("  gap %.12f",ev[0]-E0); printf("  [%.0f s]\n",now()-t0); fflush(stdout);
        if(!odd) E0=ev[0]; if(res<1e-9&&k>30){ break; } if(beta<1e-10*N) break; }
      parallel(n,1<<18,[&](u64 b,u64 e){ for(u64 i=b;i<e;i++){ double x=u[i]/beta; u[i]=v[i]; v[i]=x; } }); } } }
}
