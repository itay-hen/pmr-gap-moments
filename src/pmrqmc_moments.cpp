// The same estimators on top of the unmodified general-purpose sampler PMRQMC 1.0 (external/PMRQMC;
// Barash, Babakhani, Hen, Phys. Rev. Research 6, 013281 (2024)), for any spin-1/2 Hamiltonian it accepts.
// Observables: (a) O = sum_i sigma_i Z_i with sigma_i = 1 (default) or (-1)^i (-DSTAGGERED);
//              (b) the site average of O = Z_i. Output columns as in worldline_moments.cpp; the sign column is last.
// usage: pmrqmc_moments seed bins per_bin
#include "moment_kernel.hpp"   // first: parameters.hpp defines beta and steps as macros
#include "mainQMC.hpp"
int main(int argc,char**argv){
  if(argc!=4) return 1;
  divdiff_init(); divdiff dd(q+4,500), a1(q+4,500), a2(q+4,500), a3(q+4,500); d=&dd; dfs=&a1; ds1=&a2; ds2=&a3;
  rng_seed=std::stoi(argv[1]); rng.seed(rng_seed); init(); int bins=std::stoi(argv[2]), per=std::stoi(argv[3]);
  for(unsigned long long i=0;i<Tsteps;i++) update();
  MomentKernel K; const int R=NW+NGRID+1; std::vector<double> E,oa,ob;
  for(int B=0;B<bins;B++){ std::vector<double> acc(4+2*R+1,0.0);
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
      acc[0]+=sg*q; acc[1]+=sg*E[0]; acc[2]+=sg*oa[0]; acc[3]+=sg*oa[0]*oa[0]; acc[4+2*R]+=sg;
      for(int m=0;m<2;m++){ for(int w=0;w<NW;w++) acc[4+m*R+w]+=sg*out[m*NW+w]; for(int l=0;l<=NGRID;l++) acc[4+m*R+NW+l]+=sg*corr[m*(NGRID+1)+l]; } }
    for(double x:acc) printf("%.12g ",x/per); printf("\n"); fflush(stdout); }
  if(qmax_achieved){ fprintf(stderr,"qmax reached\n"); return 3; }
}
