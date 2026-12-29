"""Figure 4: stratification. First set, interchanged data, nu=eta=1 and nu=2, eta=1, eps = 1e-2 ... 1e-6, N=128, to t=2000."""
from common import *
EPS = ('0.01', '0.001', '0.0001', '1e-5', '1e-6'); x = np.array([float(e) for e in EPS])
R = {nu: [Run('set1_interchanged_nu%d_eta1_eps%s_N128' % (nu, e)) for e in EPS] for nu in (1, 2)}
f = plt.figure(figsize=(6.5, 3.6), layout='constrained'); top, low = f.subfigures(2, 1, height_ratios=[1, 1.15])
A = list(top.subplots(1, 2)) + list(low.subplots(1, 3))
th, u1, u2 = R[1][0].snap[2000]
field(A[0], th, 't=2000'); quiver(A[1], u1, u2, 't=2000'); print('  nu=eta=1, eps=1e-2, t=2000: max|u| = %.3g' % speed(u1, u2))
for a, nu, s in ((A[2], 1, r'$\nu=\eta=1$'), (A[3], 2, r'$\nu=2,\ \eta=1$')):
    for r, e, c in zip(R[nu], x, ('r', 'b', '#00cc00', 'm', 'c')):
        t = r['t']; a.semilogy(t, r['W2'], color=c, label=r'$\epsilon$=%.0e' % e)
        q = (t >= 100) & (t <= 400); rate = lambda y: -np.polyfit(t[q], np.log(y[q]), 1)[0]
        print('  nu=%d eta=1 eps=%.0e decay rate on [100,400]: ||u_2||_H1 %.4f, W2 %.4f' % (nu, e, rate(r['u2_H1']), rate(r['W2'])))
    a.set_title('$W_2$, ' + s); a.set_xlim(0, 2000); a.set_ylim(1e-18, 10); a.set_yticks([1e-15, 1e-10, 1e-5, 1]); a.minorticks_off(); a.set_xlabel('t')
A[2].legend(fontsize=5, labelspacing=0.1, handlelength=1, frameon=False, loc='upper right')
for nu, m1, m2, c1, c2, s in ((1, 'o-', 's-', '#0072B2', '#009E73', r'$\nu=\eta=1$'), (2, '^--', 'D--', '#E69F00', '#CC79A7', r'$\nu=2$')):
    assert all(r['t'][-1] == 2000 for r in R[nu]); W1, U1 = (np.array([r[k][-1] for r in R[nu]]) for k in ('W1', 'u1_H1'))
    A[4].loglog(x, W1, m1, ms=3, color=c1, label='$W_1$, ' + s); A[4].loglog(x, U1, m2, ms=3, mfc='w', color=c2, label=r'$\|u_1\|_{H^1}$, ' + s)
    for e, w, u, r in zip(x, W1, U1, R[nu]):
        print('  t=2000 nu=%d eps=%.0e: W1 = %.2e, ||u_1||_H1 = %.2e (%s), ||theta-eps thetabar_0|| = %.0e, ||u_2||_H1 = %.0e' % (nu, e, w, u, '%.2f eps' % (u / e) if nu == 2 else '%.1f eps^3' % (u / e**3), r['theta_minus_thetabar0_L2'][-1], r['u2_H1'][-1]))
A[4].set_title(r'$W_1$, $\|u_1\|_{H^1}$ at $t=2000$'); A[4].set_xlabel(r'$\epsilon$'); A[4].set_ylim(1e-18, 1e5); A[4].set_yticks([1e-15, 1e-10, 1e-5, 1]); A[4].minorticks_off()
A[4].legend(fontsize=5.5, loc='center left', bbox_to_anchor=(1.02, 0.5), frameon=False); label(A, 'abcde')
save(f, 'fig04')
