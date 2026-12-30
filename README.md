# Spectral-gap bounds from integrated susceptibilities in PMR-QMC

Code and data for the paper *Spectral gap estimation from integrated susceptibilities in permutation
matrix representation quantum Monte Carlo* by Joshua Kao, Nicholas Ezzell and Itay Hen (manuscript in
preparation).

The programs measure the half-interval moments `Q_k = (1/k!) int_0^{beta/2} tau^k C(tau) dtau` of an
imaginary-time correlator and its Fourier components at nonzero Matsubara frequencies, form gap estimates
from them, and turn them into upper and lower bounds on the gap that account for thermal and statistical
errors and need no prior knowledge of the gap.

## Files

| File | Purpose |
|---|---|
| `src/moment_kernel.hpp` | PMR estimator of one closed walk: all power and cosine weights and the correlator from a single bidiagonal matrix exponential |
| `src/event_moments.hpp` | The same moments from sampled event times, and exact sampling of these times for a given walk |
| `src/worldline_moments.cpp` | Continuous-time heat-bath sampler for transverse-field Ising chains and square lattices, with the walk estimator and the event-time estimator; compiled with `-DCLUSTER` (binary `cluster_moments`) it uses a continuous-time cluster update instead, for zero longitudinal field |
| `src/pmrqmc_moments.cpp` | Both estimators on top of the unmodified PMRQMC 1.0 sampler |
| `src/kernel_test.cpp` | Driver for `python/check_kernel.py` |
| `src/times_test.cpp` | Test of the sampling of event times |
| `src/lattice_gap.cpp` | Exact gap of L x L transverse-field Ising lattices up to 6x6 (Lanczos in the fully symmetric sectors; 6x6 needs about 17 GB of disk for the index file; output in `results/lattice_gap_6x6.txt`) |
| `python/check_domination.py` | Test of the inequality behind the proposition on the coupling of the magnetization |
| `external/PMRQMC/` | Unmodified files of PMRQMC 1.0 (see below) |
| `python/exact.py` | Exact references: dense thermal moments, free fermions, sparse 4x4 gap (used by all analysis scripts) |
| `python/certificate.py` | The corrections of the bound, and random tests of every inequality behind it |
| `python/check_kernel.py`, `python/check_formula.py` | High-precision checks of the estimator and of the appended-node formula |
| `python/two_level.py` | Two-level counterexample: estimates of Table I, and the bound with a supplied gap |
| `python/bounds.py` | Bounds without a supplied gap: lower bound from the purity, the moment bound with a trial gap, and the bound from nonzero frequencies, for all systems |
| `python/exact_bounds.py` | The same bounds from exact data: two-level example (Table I) and dimerized chain |
| `python/bound_figures.py` | Bound from nonzero frequencies with monotone energy integration (no quadrature); figure of the 16-spin chain with both bounds (`figures/ring16_bounds.pdf`) |
| `python/critical.py` | Critical chains: estimates against the exact gap, bounds for 8 and 16 spins, checks of the cluster sampler, `figures/critical_ring.pdf` |
| `python/critical_exact.py` | Exact thermal values of the critical-chain estimates for 8 to 20 spins from Lanczos spectral measures, and the 16-spin check of the cluster sampler |
| `python/build_pmrqmc.py` | Prepares and compiles the PMRQMC driver for one model; `beta = 0` leaves the inverse temperature to the command line |
| `python/analyze.py`, `python/figures.py` | Jackknife analysis; all figures and Table II |
| `python/extra.py` | 64-spin chain and dimerized 12-spin Heisenberg chain: Table III, bounds, comparison with exact values |
| `python/checks_report.py` | Comparison of the check runs with exact values |
| `run_production.py`, `run_extra.py`, `run_checks.py`, `run_critical.py` | Exact commands and seeds of all runs (finished files are skipped) |
| `results/` | Raw Monte Carlo batches, one line per bin, and the `summary*.json` files written by the analysis scripts |

The first line of every raw file is the command that produced it. The columns are described at the top of
`src/worldline_moments.cpp` and `src/pmrqmc_moments.cpp`.

## Use

```
pip install -r requirements.txt
make check
python3 run_production.py 5     # number of parallel processes
python3 run_extra.py 5
python3 run_checks.py 5
python3 python/figures.py
python3 python/extra.py
python3 python/checks_report.py
python3 run_critical.py 4
python3 python/bounds.py
python3 python/exact_bounds.py
python3 python/bound_figures.py
python3 python/critical.py
```

The critical-chain batches in `results/` were produced with the cluster sampler compiled without `-ffast-math`;
`run_critical.py` also lists runs of 128 and 256 spins, whose batches are not included yet.

Raw files of the PMRQMC driver hold two estimator blocks (walk) in the check runs and four (walk, then event
time) in the Heisenberg runs; the sign is always the last column. The energy runs hold `<q> <H>`.

## Origin of the code and licenses

- `external/PMRQMC/` contains unmodified files of [PMRQMC](https://github.com/LevBarash/PMRQMC) by L. Barash,
  A. Babakhani and I. Hen (Phys. Rev. Research 6, 013281 (2024)), distributed under CC BY 4.0; see the file headers.
- The worldline sampler is adapted from `manyspin.c` of
  [pmr-multipoint-correlators](https://github.com/itay-hen/pmr-multipoint-correlators) (MIT).
- Everything outside `external/` is released under the MIT License.
