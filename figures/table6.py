"""Table 6: W1 and the limit of ||u_1||_H1 at t=2000 (first set, incompatible data, eta=1, nu=1 and nu=2, N=128)."""
from common import *
print('epsilon | nu=eta=1: W1, ||u_1||_H1 | nu=2, eta=1: W1, ||u_1||_H1 | ||u_1||_H1/eps for nu=2 | largest ||theta-eps thetabar_0||, ||u_2||_H1')
for e in ('0.01', '0.001', '0.0001', '1e-5', '1e-6'):
    a, b = (Run('set1_incompatible_nu%d_eta1_eps%s_N128' % (n, e)) for n in (1, 2)); z = ('W1', 'u1_H1'); assert a['t'][-1] == b['t'][-1] == 2000
    print('%-7s | %.2e  %.2e | %.2e  %.2e | %.2f | %.0e  %.0e' % ((e,) + tuple(a[k][-1] for k in z) + tuple(b[k][-1] for k in z) + (b['u1_H1'][-1] / float(e),) + tuple(max(a[k][-1], b[k][-1]) for k in ('theta_minus_thetabar0_L2', 'u2_H1'))))
