"""Figure 7: approach to a traveling wave, eps=0.2, nu=eta=1, to t=100000: relative measure and fitted period."""
from common import *
D = np.genfromtxt(os.path.join(DATA, 'long_runs', 'traveling_measure.csv'), delimiter=',', names=True)
f, A = plt.subplots(1, 2, figsize=(6.5, 2.4), layout='constrained')
for N, c, s in ((128, '#2a78d6', 'o'), (192, '#eb6834', 's'), (256, '#1f9e6e', '^')):
    d = D[(D['nu'] == 1) & (D['eta'] == 1) & (D['epsilon'] == 0.2) & (D['N'] == N)]
    A[0].loglog(d['a'], d['measure_theta'], '-', marker=s, ms=3, color=c, label=r'$\theta$, $N=%d$' % N)
    A[0].loglog(d['a'], d['measure_u'], '--', marker=s, ms=3, mfc='white', color=c, label=r'$u$, $N=%d$' % N)
    A[1].semilogx(d['a'], d['fitted_T'], '-', marker=s, ms=3, color=c, label='$N=%d$' % N)
    print('  N=%d: T = %.2f at a=%g, measure of theta %.1e at a=%g and %.1e at a=80000' % (N, d['fitted_T'][-1], d['a'][-1], d['measure_theta'][0], d['a'][0], d['measure_theta'][d['a'] == 80000][0]))
A[0].set_title('Relative traveling-wave measure'); A[0].set_ylim(1e-15, 3e-3); A[1].set_title('Fitted period $T$'); A[1].set_ylim(45, 52)
for a in A: a.set_xlabel('start time $a$'); a.set_xlim(400, 1.2e5); a.grid(color='#e8e8e8'); a.set_axisbelow(True)
A[0].legend(frameon=False, ncol=2, loc='lower left'); A[1].legend(frameon=False, loc='lower right'); label(A, 'ab')
save(f, 'fig07')
