"""Figure 13: bounded oscillation. Second set, incompatible data, nu=eta=0.5, eps=15, N=256: one sample point and norms."""
from common import *
r = Run('set2_incompatible_nu0.5_eta0.5_eps15_N256')
f, A = plt.subplots(1, 4, figsize=(6.5, 1.6), layout='constrained')
for a, lo, lw in ((A[0], 0, 0.3), (A[1], 9900, 0.8)): tracking(a, r, lo, 10000, (2,), r'$\theta$ at one point', lw); a.set_ylim(-15, 20)
for a, lo in ((A[2], 0), (A[3], 9900)): w_norms(a, r, lo, 10000, (5000, 10000), (1, 1e17), fit_w3=False)
label(A, 'abcd'); save(f, 'fig13')
