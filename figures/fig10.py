"""Figure 10: periodic solution. Second set, incompatible data, nu=eta=1, eps=7, N=256: sample points and norms."""
from common import *
r = Run('set2_incompatible_nu1_eta1_eps7_N256'); t = r['t']; m = (t >= 1000) & (t <= 1010)
f, A = plt.subplots(1, 3, figsize=(6.5, 1.9), layout='constrained')
tracking(A[0], r, 1001, 1060); w_norms(A[1], r, 0, 1200, (600, 1200), (1, 1e22))
A[2].plot(t[m], r['W2'][m], 'b'); A[2].set_xlim(1000, 1010); A[2].set_xlabel('t'); A[2].set_title('$W_2$'); label(A, 'abc')
save(f, 'fig10')
