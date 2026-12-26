"""Figure 5: non-stratified steady state. Second set, incompatible data, nu=eta=1, eps=6, N=256."""
from common import *
r = Run('set2_incompatible_nu1_eta1_eps6_N256'); th, u1, u2 = r.snap[600]
f, A = plt.subplots(1, 4, figsize=(6.5, 1.6), layout='constrained')
field(A[0], th, 't=600'); quiver(A[1], u1, u2, 't=600'); print('  t=600: max|u| = %.3g' % speed(u1, u2))
tracking(A[2], r, 0, 1200, title='$\\theta$ at 3 points'); w_norms(A[3], r, 0, 1200, (600, 1200), (1, 1e13)); label(A, 'abcd')
save(f, 'fig05')
