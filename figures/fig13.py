"""Figure 13: bounded oscillation. Second set, interchanged data, nu=eta=0.5, eps=15, N=256: one sample point and norms."""
from common import *
r = Run('set2_interchanged_nu0.5_eta0.5_eps15_N256')
f, A = plt.subplots(1, 4, figsize=(6.5, 1.6), layout='constrained')
for a, lo, lw in ((A[0], 0, 0.3), (A[1], 9900, 0.8)): tracking(a, r, lo, 10000, (2,), r'$\theta$ at one point', lw); a.set_ylim(-15, 20)
w_norms(A[2], r, 0, 10000, (5000, 10000), (1, 1e20), [1, 1e6, 1e12, 1e18], (100, 100))
w_norms(A[3], r, 9900, 10000, (5000, 10000), (1, 1e20), [1, 1e6, 1e12, 1e18], legend=None)
label(A, 'abcd'); save(f, 'fig13')
