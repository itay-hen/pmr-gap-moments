"""Check runs against exact thermal moments: relative errors and pulls."""
from analyze import *; from validate import compare
import warnings; warnings.filterwarnings("ignore")
def rep(name, T, b, c, lab):
    r = load(name); m, e, ex, s = compare(r, T, b, c, w=40); print(f"{name:20s} {lab:12s} rel.err %", np.round(100*e[:7]/abs(ex[:7]), 2), "pulls", np.round(s[:7], 1), "max |pull| of C(tau)", round(np.nanmax(abs(s[8:])), 1)); return e[:7]
H, z = tfim_dense('c', 4, 1, .13, .7); O = [z.sum(1)], [z[:, i] for i in range(4)]
for i in (0, 1):
    T = Thermal(H, O[i]); rep("pmrqmc_four_b6", T, 6, 4+40*i, "PMRQMC "+"Mz"[i])
    a = rep("walk_four_b6", T, 6, 4+40*i, "walk "+"Mz"[i]); c = rep("walk_four_b6", T, 6, 84+40*i, "event "+"Mz"[i]); print("   error ratio walk/event", np.round(a/c, 2))
H, z = tfim_dense('c', 8, 1, 0, 1.5); O = [z.sum(1)], [z[:, i] for i in range(8)]
for i in (0, 1):
    T = Thermal(H, O[i]); a = rep("walk_ring8_b8", T, 8, 4+40*i, "walk "+"Mz"[i]); c = rep("walk_ring8_b8", T, 8, 84+40*i, "event "+"Mz"[i]); print("   error ratio walk/event", np.round(a/c, 2))
H, z = heisenberg_dense(6); O = [z@((-1.)**np.arange(6))], [z[:, i] for i in range(6)]
for i in (0, 1): rep("pmrqmc_heis6_b4", Thermal(H, O[i]), 4, 4+40*i, "PMRQMC "+"Mz"[i])
print("mean sign", load("pmrqmc_heis6_b4")[:, -1].mean())
