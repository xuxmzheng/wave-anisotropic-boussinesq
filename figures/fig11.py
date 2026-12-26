"""Figure 11: relative periodic solution. First set, incompatible data, nu=eta=1, eps=0.6, N=192: sample points and norms."""
from common import *
r = Run('set1_incompatible_nu1_eta1_eps0.6_N192_early'); t = r['t']; m = (t >= 500) & (t <= 550); P4 = 4 * 3.902385
f, A = plt.subplots(1, 3, figsize=(6.5, 1.9), layout='constrained')
tracking(A[0], r, 500, 550); w_norms(A[1], r, 0, 600, (300, 600), (1, 1e12)); shifted = np.interp(t[m] - P4, t, r['W2'])
A[2].plot(t[m], r['W2'][m], 'r', label='$W_2(t)$'); A[2].plot(t[m], shifted, 'b--', label='$W_2(t-%.2f)$' % P4)
A[2].set_xlim(500, 550); A[2].set_xlabel('t'); A[2].set_title('$W_2$'); A[2].legend(loc='upper right', fontsize=6); label(A, 'abc')
q = t[m] - P4 >= 500; print('  largest difference of the two curves in [c], relative to max W2: %.1e' % (abs(r['W2'][m] - shifted)[q].max() / r['W2'][m].max()))
save(f, 'fig11')
