// Reads "q beta" then E_0..E_q then o_0..o_q; prints the NW weights and the NGRID+1 correlator values.
#include "moment_kernel.hpp"
#include <chrono>
int main() {
  int q; double beta;
  while (scanf("%d %lf", &q, &beta) == 2) {
    std::vector<double> E(q+1), o(q+1); for (auto& x : E) if (scanf("%lf", &x) != 1) return 1;
    for (auto& x : o) if (scanf("%lf", &x) != 1) return 1;
    MomentKernel K; const double* ob[1] = {o.data()}; double o0[1] = {o[0]}, out[NW], corr[NGRID+1];
    auto t0 = std::chrono::steady_clock::now(); K.evaluate(q, E.data(), beta, 1, ob, o0, out, corr);
    double el = std::chrono::duration<double>(std::chrono::steady_clock::now()-t0).count();
    for (double x : out) printf("%.17g ", x); for (double x : corr) printf("%.17g ", x); printf("%.4g\n", el);
  }
}
