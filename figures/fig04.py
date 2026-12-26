"""Figure 4: stratification. First set, incompatible data, nu=eta=1 and nu=2, eta=1, eps = 1e-2 ... 1e-6, N=128."""
from common import *
EPS = ('0.01', '0.001', '0.0001', '1e-5', '1e-6')
f = plt.figure(figsize=(5.6, 5.0), layout='constrained'); G = f.add_gridspec(3, 2)
A = [f.add_subplot(G[i, j]) for i in range(3) for j in range(2)]
th, u1, u2 = Run('set1_incompatible_nu1_eta1_eps0.01_N128').snap[2000]
field(A[0], th, 't=2000'); quiver(A[1], u1, u2, 't=2000'); print('  nu=eta=1, eps=1e-2, t=2000: max|u| = %.3g' % speed(u1, u2))
for j, (nu, s) in enumerate(((1, r'$\nu=\eta=1$'), (2, r'$\nu=2,\ \eta=1$'))):
    for e, c in zip(EPS, ('r', 'b', '#00ff00', 'm', 'c')):
        r = Run('set1_incompatible_nu%d_eta1_eps%s_N128' % (nu, e)); t = r['t']; m = t <= 1000
        for a, k, l in ((A[2 + j], 'W2', '$W_2$'), (A[4 + j], 'u1_H1', r'$\|u_1\|_{H^1}$')):
            a.semilogy(t[m], r[k][m], color=c, label=r'$\epsilon$=' + e); a.set_title(l + ', ' + s)
            a.set_xlim(0, 1000); a.set_ylim(1e-18, 10); a.set_yticks([1e-15, 1e-10, 1e-5, 1])
        q = (t >= 100) & (t <= 400); rate = lambda y: -np.polyfit(t[q], np.log(y[q]), 1)[0]
        print('  nu=%d eta=1 eps=%-6s decay rate on [100,400]: ||u_2||_H1 %.4f, W2 %.4f' % (nu, e, rate(r['u2_H1']), rate(r['W2'])))
A[4].set_xlabel('t'); A[5].set_xlabel('t'); label(A, 'abcdef')
f.legend(*A[2].get_legend_handles_labels(), loc='outside upper center', ncol=5, frameon=False)
save(f, 'fig04')
