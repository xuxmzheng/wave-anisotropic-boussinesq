"""Figure 11: relative periodic solution. First set, interchanged data, nu=eta=1, eps=0.6, N=192: sample points and norms."""
from common import *
r = Run('set1_interchanged_nu1_eta1_eps0.6_N192_early')
f, A = plt.subplots(1, 2, figsize=(5.2, 2.0), layout='constrained')
tracking(A[0], r, 500, 550); w_norms(A[1], r, 0, 600, (300, 600), (1, 1e10), [1, 1e3, 1e6, 1e9], (10, 10), legend=dict(loc='center right', bbox_to_anchor=(1, 0.45))); label(A, 'ab')
save(f, 'fig11')
