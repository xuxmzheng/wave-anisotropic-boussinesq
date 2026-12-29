"""Figure 6: traveling wave. First set, interchanged data, nu=eta=1, eps=0.2, N=256, t <= 600."""
from common import *
r = Run('set1_interchanged_nu1_eta1_eps0.2_N256_early')
f, A = plt.subplots(1, 2, figsize=(5.2, 2.0), layout='constrained')
tracking(A[0], r, 0, 600); w_norms(A[1], r, 0, 600, (300, 600), (1, 1e14), [1, 1e4, 1e8, 1e12]); label(A, 'ab')
save(f, 'fig06')
