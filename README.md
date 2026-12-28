# Spectral-gap bounds from integrated susceptibilities in PMR-QMC

Code and data for the paper *Spectral gap estimation from integrated susceptibilities in permutation
matrix representation quantum Monte Carlo* by Itay Hen (manuscript in preparation).

The programs measure the half-interval moments `Q_k = (1/k!) int_0^{beta/2} tau^k C(tau) dtau` of an
imaginary-time correlator, form gap estimates from their ratios, and turn them into upper bounds on the
gap that account for thermal and statistical errors.

## Files

| File | Purpose |
|---|---|
| `src/moment_kernel.hpp` | PMR estimator of one closed walk: all power and cosine weights and the correlator from a single bidiagonal matrix exponential |
| `src/worldline_moments.cpp` | Continuous-time heat-bath sampler for transverse-field Ising chains and square lattices, with the walk estimator and the event-time estimator |
| `src/pmrqmc_moments.cpp` | The same walk estimator on top of the unmodified PMRQMC 1.0 sampler |
| `src/kernel_test.cpp` | Driver for `python/check_kernel.py` |
| `external/PMRQMC/` | Unmodified files of PMRQMC 1.0 (see below) |
| `python/exact.py` | Exact references: dense thermal moments, free fermions, sparse 4x4 gap (used by all analysis scripts) |
| `python/certificate.py` | The corrections of the bound, and random tests of every inequality behind it |
| `python/check_kernel.py`, `python/check_formula.py` | High-precision checks of the estimator and of the appended-node formula |
| `python/two_level.py` | Two-level counterexample (Table I) |
| `python/build_pmrqmc.py` | Prepares and compiles the PMRQMC driver for one model |
| `python/analyze.py`, `python/figures.py` | Jackknife analysis; all figures and Table II |
| `python/checks_report.py` | Comparison of the check runs with exact values |
| `run_production.py`, `run_checks.py` | Exact commands and seeds of all runs (finished files are skipped) |
| `results/` | Raw Monte Carlo batches, one line per bin, and `summary.json` |

The first line of every raw file is the command that produced it. The columns are described at the top of
`src/worldline_moments.cpp` and `src/pmrqmc_moments.cpp`.

## Use

```
pip install -r requirements.txt
make check
python3 run_production.py 5     # number of parallel processes
python3 run_checks.py 5
python3 python/figures.py
python3 python/checks_report.py
```

## Origin of the code and licenses

- `external/PMRQMC/` contains unmodified files of [PMRQMC](https://github.com/LevBarash/PMRQMC) by L. Barash,
  A. Babakhani and I. Hen (Phys. Rev. Research 6, 013281 (2024)), distributed under CC BY 4.0; see the file headers.
- The worldline sampler is adapted from `manyspin.c` of
  [pmr-multipoint-correlators](https://github.com/itay-hen/pmr-multipoint-correlators) (MIT).
- Everything outside `external/` is released under the MIT License.
