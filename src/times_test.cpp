// Test of draw_times: mean step times of a three-step walk against direct integration of their density.
#include "event_moments.hpp"
#include <random>
int main(){ std::mt19937_64 r(3); std::uniform_real_distribution<double> u(0,1); double E[4]={-6,2,9,-1}; double b=1.3; std::vector<double> t; int n=2000000; double m[3]={0},s[3]={0};
 for(int i=0;i<n;i++){ draw_times(3,E,b,[&]{return u(r);},t); for(int k=0;k<3;k++){m[k]+=t[k]; s[k]+=t[k]*t[k];} }
 // brute-force quadrature
 int G=240; double h=b/G, Z=0,q[3]={0}; for(int i=0;i<G;i++)for(int j=i;j<G;j++)for(int k=j;k<G;k++){ double w=(i==j&&j==k)?1/6.:(i==j||j==k)?.5:1; double x=(i+.5)*h,y=(j+.5)*h,z=(k+.5)*h; w*=exp(-(E[0]*x+E[1]*(y-x)+E[2]*(z-y)+E[3]*(b-z))); Z+=w;q[0]+=w*x;q[1]+=w*y;q[2]+=w*z; }
 bool ok=true; for(int k=0;k<3;k++){ double e=sqrt((s[k]/n-m[k]*m[k]/n/n)/n), x=q[k]/Z; ok=ok && fabs(m[k]/n-x)<4*e; printf("mean t_%d = %.5f +- %.5f, integral %.5f\n",k+1,m[k]/n,e,x); }
 puts(ok?"PASS":"FAIL"); return !ok; }
