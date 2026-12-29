"""Figure 10: periodic solution. Second set, interchanged data, nu=eta=1, eps=7, N=256: sample points and norms."""
from common import *
r = Run('set2_interchanged_nu1_eta1_eps7_N256'); t = r['t']; m = (t >= 1000) & (t <= 1010)
f, A = plt.subplots(1, 3, figsize=(6.5, 1.9), layout='constrained')
tracking(A[0], r, 1000, 1060); w_norms(A[1], r, 0, 1200, (600, 1200), (1, 1e11), [1, 1e3, 1e6, 1e9], (120, 20), legend=dict(loc='center right', bbox_to_anchor=(1, 0.45)))
A[2].plot(t[m], r['W2'][m], 'b'); A[2].set_xlim(1000, 1010); A[2].set_xlabel('t'); A[2].set_title('$W_2$'); label(A, 'abc')
save(f, 'fig10')
