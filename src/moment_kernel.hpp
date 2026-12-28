// Exact configuration-level estimators of imaginary-time moments for a closed PMR walk.
//
// A walk visits basis states z_0,...,z_q (z_q = z_0) with diagonal energies E_0,...,E_q. With the
// bidiagonal matrix T (T_jj = -E_j, T_{j,j+1} = c > 0) every divided difference of the exponential is a
// matrix element, (exp(t T))_{ij} = (-c)^{j-i} exp(-t[E_i,...,E_j]). The conditional expectation of
//   int_0^L f(tau) O(tau) O dtau,   L = beta/2,
// given the walk is therefore  O(z_0) <e_0| e^{LT} Z_f(L)> / <e_0| e^{beta T} e_q>,  where
//   x' = T x, x(0) = e_q,     Z_f' = T Z_f + diag(O) f(tau) x,   Z_f(0) = 0.
// For f = tau^k/k! and f = cos(w tau) the products f x obey linear equations themselves, so that one
// matrix exponential yields all weights at once. The exponential is applied in short Taylor steps after a
// shift that makes every coefficient of the power weights nonnegative; no time grid or quadrature is used.
// Cost: O(K q (q + beta*spread(E))) operations for K weights.
#pragma once
#include <vector>
#include <cmath>
#include <algorithm>
#include <cstdio>
#include <cstdlib>

const int NPOW = 4;            // tau^k/k!, k = 0..NPOW-1
const int NCOS = 3;            // cos(2 pi j tau/beta), j = 1..NCOS
const int NW   = NPOW + NCOS;  // weights per observable
const int NGRID = 32;          // correlator values at tau = L*l/NGRID, l = 0..NGRID (for the fits only)

class MomentKernel {
  typedef std::vector<double> V;
  std::vector<V> X, dX; std::vector<std::vector<V>> Z, dZ; V row, drow, tmp; std::vector<V> rows; V diag;
  int n; double c;
  void mulT(const V& a, V& b) const {               // b = (T + shift) a, acting on columns
    const double *A = a.data(), *D = diag.data(); double *B = b.data(); const double cc = c;
    for (int i = 0; i < n-1; i++) B[i] = D[i]*A[i] + cc*A[i+1];
    B[n-1] = D[n-1]*A[n-1];
  }
  void mulTrow(const V& a, V& b) const {            // b = a (T + shift), acting on rows
    const double *A = a.data(), *D = diag.data(); double *B = b.data(); const double cc = c;
    B[0] = D[0]*A[0];
    for (int i = 1; i < n; i++) B[i] = D[i]*A[i] + cc*A[i-1];
  }
public:
  // E[0..q]: energies; obs[m][0..q]: values of observable m along the walk; o0[m]: prefactor O(z_0).
  // out[m*NW + w]: integral over [0, beta/2] with weight w; corr[m*(NGRID+1)+l]: correlator at grid time l.
  void evaluate(int q, const double* E, double beta, int nobs, const double* const* obs, const double* o0,
                double* out, double* corr) {
    n = q+1; const double L = 0.5*beta; const int nx = NPOW + 2*NCOS;
    double Emax = *std::max_element(E, E+n), Emin = *std::min_element(E, E+n);
    c = std::max(1, q)/beta; diag.resize(n);
    for (int i = 0; i < n; i++) diag[i] = Emax - E[i];
    const double om = 2*M_PI/beta, norm = (Emax-Emin) + c + NCOS*om + 1;
    int per = std::max(1, (int)std::ceil(L*norm/6.0/NGRID)); const double dt = L/(per*NGRID);
    const int maxterm = 200; const double a = norm*dt;
    auto fit = [&](V& v){ v.assign(n, 0.0); };
    // rows e_0^T exp(s T) at s = L + (L - tau_l)
    row.assign(n, 0.0); row[0] = 1; fit(drow); fit(tmp); rows.resize(NGRID+1);
    for (int l = 0; l < 2*NGRID; l++) {
      if (l >= NGRID) rows[2*NGRID-l] = row;
      for (int p = 0; p < per; p++) {
        drow = row; double est = 1;
        for (int t = 1; t <= maxterm; t++) {
          mulTrow(drow, tmp); double f = dt/t; for (int i = 0; i < n; i++) { drow[i] = tmp[i]*f; row[i] += drow[i]; }
          est *= a/t; if (est < 1e-18 && t > a) break;
        }
        double m = 0; for (int i = 0; i < n; i++) m = std::max(m, row[i]); m = 1/m; for (int i = 0; i < n; i++) row[i] *= m;
      }
    }
    rows[0] = row;
    X.resize(nx); dX.resize(nx); for (int k = 0; k < nx; k++) { fit(X[k]); fit(dX[k]); }
    Z.resize(nobs); dZ.resize(nobs);
    for (int m = 0; m < nobs; m++) { Z[m].resize(NW); dZ[m].resize(NW); for (int w = 0; w < NW; w++) { fit(Z[m][w]); fit(dZ[m][w]); } }
    X[0][q] = 1; for (int j = 0; j < NCOS; j++) X[NPOW+2*j][q] = 1;
    std::vector<V> nX(nx); for (auto& v : nX) v.resize(n);
    auto record = [&](int l){
      double den = 0; for (int i = 0; i < n; i++) den += rows[l][i]*X[0][i];
      for (int m = 0; m < nobs; m++) { double s = 0; const double* o = obs[m]; for (int i = 0; i < n; i++) s += rows[l][i]*o[i]*X[0][i];
        corr[m*(NGRID+1)+l] = o0[m]*s/den; }
      return den; };
    record(0);
    for (int l = 0; l < NGRID; l++) {
      for (int p = 0; p < per; p++) {
        dX = X; for (int m = 0; m < nobs; m++) dZ[m] = Z[m];
        double est = 1;
        for (int t = 1; t <= maxterm; t++) {
          const double f = dt/t;
          for (int m = 0; m < nobs; m++) { const double* o = obs[m];
            for (int w = 0; w < NW; w++) {
              const V& src = dX[w < NPOW ? w : NPOW + 2*(w-NPOW)]; mulT(dZ[m][w], tmp);
              double *dz = dZ[m][w].data(), *z = Z[m][w].data(); const double *s = src.data(), *tm = tmp.data();
              for (int i = 0; i < n; i++) { dz[i] = f*(tm[i] + o[i]*s[i]); z[i] += dz[i]; } } }
          for (int k = 0; k < nx; k++) mulT(dX[k], nX[k]);
          for (int k = 1; k < NPOW; k++) for (int i = 0; i < n; i++) nX[k][i] += dX[k-1][i];
          for (int j = 0; j < NCOS; j++) { double w = om*(j+1); double *cn = nX[NPOW+2*j].data(), *sn = nX[NPOW+2*j+1].data();
            const double *co = dX[NPOW+2*j].data(), *si = dX[NPOW+2*j+1].data();
            for (int i = 0; i < n; i++) { cn[i] -= w*si[i]; sn[i] += w*co[i]; } }
          for (int k = 0; k < nx; k++) { double *d = dX[k].data(), *x = X[k].data(); const double* y = nX[k].data();
            for (int i = 0; i < n; i++) { d[i] = f*y[i]; x[i] += d[i]; } }
          est *= a/t; if (est < 1e-19 && t > a) break;
        }
        double m = 0; for (int i = 0; i < n; i++) m = std::max(m, X[0][i]); m = 1/m;
        for (auto& v : X) for (double& y : v) y *= m;
        for (auto& zz : Z) for (auto& v : zz) for (double& y : v) y *= m;
      }
      record(l+1);
    }
    double den = 0; for (int i = 0; i < n; i++) den += rows[NGRID][i]*X[0][i];
    for (int m = 0; m < nobs; m++) for (int w = 0; w < NW; w++) {
      double s = 0; for (int i = 0; i < n; i++) s += rows[NGRID][i]*Z[m][w][i];
      out[m*NW+w] = o0[m]*s/den; }
  }
};
