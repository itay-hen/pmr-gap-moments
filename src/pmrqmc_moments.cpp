// The same estimators on top of the unmodified general-purpose sampler PMRQMC 1.0 (external/PMRQMC;
// Barash, Babakhani, Hen, Phys. Rev. Research 6, 013281 (2024)), for any spin-1/2 Hamiltonian it accepts.
// Observables: (a) O = sum_i sigma_i Z_i with sigma_i = 1 (default) or (-1)^i (-DSTAGGERED);
//              (b) the site average of O = Z_i. Output columns as in worldline_moments.cpp: walk estimators, then
// the event-time estimators at step times drawn for the given walk (draw_times); the sign column is last.
// usage: pmrqmc_moments seed bins per_bin [beta] [updates]   (beta: only if built with -DRUNTIME_BETA)
// with `updates` given, only `<q> <H>` is printed per bin, measured every that many updates (H: measure_H of PMRQMC)
#include "event_moments.hpp"   // first: parameters.hpp defines beta and steps as macros
#include "mainQMC.hpp"
int main(int argc,char**argv){
  if(argc<4) return 1;
#ifdef RUNTIME_BETA
  if(argc<5) return 1; beta_runtime=std::stod(argv[4]);
#endif
  const int only=argc>5?std::stoi(argv[5]):0;
  divdiff_init(); divdiff dd(q+4,500), a1(q+4,500), a2(q+4,500), a3(q+4,500); d=&dd; dfs=&a1; ds1=&a2; ds2=&a3;
  rng_seed=std::stoi(argv[1]); rng.seed(rng_seed); init();
#ifdef STAGGERED   // moment runs start from the Neel state: with nonzero total Z they can remain there at low temperature
  if(!only){ lattice=0; for(int i=0;i<N;i+=2) lattice.set(i); z=lattice; GetEnergies(); currWeight=UpdateWeight(); }
#endif
  int bins=std::stoi(argv[2]), per=std::stoi(argv[3]);
  for(unsigned long long i=0;i<Tsteps;i++) update();
  if(only){ for(int B=0;B<bins;B++){ double Q=0,H=0; for(int it=0;it<per;it++){ for(int i=0;i<only;i++) update(); currWeight=GetWeight(); if(currWeight.sgn()<=0) return 4; Q+=q; H+=measure_H(); }
      printf("%.12g %.12g\n",Q/per,H/per); fflush(stdout); } return qmax_achieved?3:0; }
  std::mt19937 time_rng(rng_seed+7654321u);
  MomentKernel K; const int R=NW+NGRID+1; std::vector<double> E,oa,ob,t,ja,ev(2*R); std::vector<std::vector<double>> ts(N),js(N);
  auto U=[&](){ return (time_rng()+0.5)/4294967296.0; };
  for(int B=0;B<bins;B++){ std::vector<double> acc(4+4*R+1,0.0);
    for(int it=0;it<per;it++){ for(int i=0;i<stepsPerMeasurement;i++) update();
      currWeight=GetWeight(); double sg=currWeight.sgn(); std::bitset<N> st=lattice; E.assign(Energies,Energies+q+1); oa.resize(q+1); ob.resize(q+1);
      for(int k=0;k<=q;k++){ double M=0; for(int i=0;i<N;i++){ double v=st[i]?1:-1;
#ifdef STAGGERED
          if(i&1) v=-v;
#endif
          M+=v; }
        oa[k]=M; ob[k]=1-2.0*(st^lattice).count()/N; if(k<q) st^=P_matrix[Sq[k]]; }
      if(st!=lattice){ fprintf(stderr,"open walk\n"); return 2; }
      double out[2*NW],corr[2*(NGRID+1)]; const double* obs[2]={oa.data(),ob.data()}; double o0[2]={oa[0],1.0};
      K.evaluate(q,E.data(),beta,2,obs,o0,out,corr);
      acc[0]+=sg*q; acc[1]+=sg*E[0]; acc[2]+=sg*oa[0]; acc[3]+=sg*oa[0]*oa[0]; acc[4+4*R]+=sg;
      for(int m=0;m<2;m++){ for(int w=0;w<NW;w++) acc[4+m*R+w]+=sg*out[m*NW+w]; for(int l=0;l<=NGRID;l++) acc[4+m*R+NW+l]+=sg*corr[m*(NGRID+1)+l]; }
      draw_times(q,E.data(),beta,U,t); ja.resize(q); for(int k=0;k<q;k++) ja[k]=oa[k+1]-oa[k];
      std::fill(ev.begin(),ev.end(),0.0); event_time(t,ja,oa[0],&ev[0],1.0,beta);
      for(int i=0;i<N;i++){ ts[i].clear(); js[i].clear(); } st=lattice;
      for(int k=0;k<q;k++){ std::bitset<N> nx=st^P_matrix[Sq[k]]; for(int i=0;i<N;i++) if(nx[i]!=st[i]){ ts[i].push_back(t[k]); js[i].push_back(nx[i]?2.0:-2.0); } st=nx; }
      for(int i=0;i<N;i++) event_time(ts[i],js[i],lattice[i]?1.0:-1.0,&ev[R],1.0/N,beta);
      for(int m=0;m<2*R;m++) acc[4+2*R+m]+=sg*ev[m]; }
    for(double x:acc) printf("%.12g ",x/per); printf("\n"); fflush(stdout); }
  if(qmax_achieved){ fprintf(stderr,"qmax reached\n"); return 3; }
}
