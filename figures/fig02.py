"""Figure 2: compatible and incompatible data, first set, eps=0.2, nu=eta=1, N=128, to t=10^4."""
from common import *
C = Run('set1_compatible_nu1_eta1_eps0.2_N128'); J = Run('set1_incompatible_nu1_eta1_eps0.2_N128_10000')
f, A = plt.subplots(1, 4, figsize=(6.5, 1.6), layout='constrained', gridspec_kw=dict(width_ratios=[1, 1, 1, 0.62]))
for a, k, s in zip(A, ('W2', 'u2_H1', 'ubar1_L2'), ('$W_2$', r'$\|u_2\|_{H^1}$', r'$\|\bar u_1\|_{L^2}$')):
    a.semilogy(C['t'], C[k], 'b', label='compatible'); a.semilogy(J['t'], J[k], 'r', lw=0.6, label='incompatible')
    a.set_xlim(0, 10000); a.set_xticks([0, 5000, 10000]); a.set_xlabel('t'); a.set_title(s)
A[0].legend(loc='center right', frameon=False, handlelength=1)
th, u1, u2 = C.snap[10000]; quiver(A[3], u1, u2, r'$u$, $t=10^4$', step=8, scale=10 * speed(u1, u2)); A[3].set_aspect('equal')
for s in A[3].spines.values(): s.set_visible(True)
print('  compatible run: ||ubar_1|| = %.3g at t=0, %.3g at t=10, %.3g at t=10^4' % tuple(C['ubar1_L2'][np.argmin(abs(C['t'] - t))] for t in (0, 10, 10000)))
print('  t=10^4: max|u| = %.3g, max|theta| = %.2g' % (speed(u1, u2), abs(th).max()))
save(f, 'fig02')
