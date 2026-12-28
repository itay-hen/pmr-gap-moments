"""Compare Monte Carlo batches with exact thermal moments: python3 validate.py file model args..."""
import sys, numpy as np
from exact import *
def load(fn): return np.loadtxt(fn, ndmin=2)
def compare(raw, T, b, col, mean_sq=0.0, w=7):
    x = raw[:, col:col+w]; m = x.mean(0); e = x.std(0, ddof=1)/np.sqrt(len(x)); ex = T.data(b, connected=False)[:w]
    return m, e, ex, (m-ex)/e
