"""Figure 5: non-stratified steady state. Second set, interchanged data, nu=eta=1, eps=6, N=256."""
from common import *
r = Run('set2_interchanged_nu1_eta1_eps6_N256'); th, u1, u2 = r.snap[600]
f, A = plt.subplots(1, 4, figsize=(6.5, 1.75), layout='constrained')
field(A[0], th, 't=600'); quiver(A[1], u1, u2, 't=600'); print('  t=600: max|u| = %.3g' % speed(u1, u2))
tracking(A[2], r, 0, 1200, title=''); w_norms(A[3], r, 0, 1200, (600, 1200), (1, 1e13), [1, 1e4, 1e8, 1e12], legend=None, title='')
for ax in A[2:]: ax.set_xticks([0, 600, 1200])
# The names of the curves are next to the curves, and the letters of the panels are below the panels.
fit = [l.get_label() for l in A[3].lines if l.get_linestyle() == '--'][0]
A[3].text(600, 4e9, '$W_1$', ha='center', va='bottom', color=RED); A[3].text(600, 1.5e7, 'dashed: ' + fit, ha='center', va='top', fontsize=6, color='m')
A[3].text(600, 1e2, '$W_2$', ha='center', va='bottom', color=BLUE)
for ax, s in zip(A, 'abcd'): ax.set_xlabel((ax.get_xlabel() or '\n') + '\n[%s]' % s, fontsize=8)
save(f, 'fig05')
