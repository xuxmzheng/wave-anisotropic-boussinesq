"""Figure 3: compatible data, first set, nu=eta=1: W2, the norm of the mean shear, and the final shear."""
from common import *
runs = (('0.001', 64, 1000), ('0.02', 128, 1000), ('0.2', 128, 1000), ('1', 128, 200), ('5', 256, 100))
f, A = plt.subplots(1, 3, figsize=(6.5, 1.8), layout='constrained')
for (e, N, tend), c in zip(runs, ('#1f77b4', '#2ca02c', '#ff7f0e', '#d62728', '#9467bd')):
    r = Run('set1_compatible_nu1_eta1_eps%s_N%d' % (e, N)); t = r['t']; eps = float(e)
    m = t <= 1000; A[0].semilogy(t[m], r['W2'][m] / eps, color=c)
    m = t <= 30; A[1].plot(t[m], r['ubar1_L2'][m] / eps, color=c, label=r'$\epsilon=%s$' % e)
    ub = r.snap[tend][1].mean(0) / eps; n = len(ub); x = np.linspace(0, 2 * np.pi, 400)
    h = np.fft.rfft(ub) / n; A[2].plot(x, h[0].real + 2 * sum((h[k] * np.exp(1j * k * x)).real for k in range(1, n // 2)), color=c)
    print('  eps=%-6s ||ubar_1|| at t=%d relative to t=0: %.4g   max||u_2||_H1/eps = %.3g' % (e, tend, r['ubar1_L2'][np.argmin(abs(t - tend))] / r['ubar1_L2'][0], r['u2_H1'].max() / eps))
A[0].set_title(r'$W_2/\epsilon$'); A[0].set_xlim(0, 1000); A[0].set_ylim(1e-18, 1e4); A[0].set_xlabel('t')
A[1].set_title(r'$\|\bar u_1\|/\epsilon$'); A[1].set_xlim(0, 30); A[1].set_ylim(-0.5, 19); A[1].set_xlabel('t'); A[1].legend(ncol=2, frameon=False, handlelength=1)
A[2].set_title(r'final $\bar u_1(x_2)/\epsilon$'); A[2].set_xlim(0, 2 * np.pi); A[2].set_xlabel('$x_2$'); A[2].set_xticks([0, np.pi, 2 * np.pi], ['0', r'$\pi$', r'$2\pi$'])
save(f, 'fig03')
