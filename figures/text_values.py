"""Numbers that the paper gives in the text of Sections 4.1, 5, 6.1, 6.2 and 6.3."""
from common import *
L2 = lambda f: np.sqrt(np.mean(f**2)) * 2 * np.pi
at = lambda r, key, t: r[key][np.argmin(abs(r['t'] - t))]

print('Section 4.1, unforced data: ||ubar_1|| at the end of the run on two meshes (stored in single precision, about 1e-7)')
for e, N1, N2 in (('0.001', 64, 96), ('1', 128, 192), ('5', 256, 192)):
    a, b = (Run('set1_unforced_nu1_eta1_eps%s_N%d' % (e, N))['ubar1_L2'][-1] for N in (N1, N2))
    print('  eps=%-6s N=%d: %.7e   N=%d: %.7e   relative difference %.0e' % (e, N1, a, N2, b, abs(a / b - 1)))

print('Section 5, unforced data, eps=0.001 and the linear solution (run with eps=1e-7, divided by eps)')
a, b = Run('set1_unforced_nu1_eta1_eps0.001_N64'), Run('set1_unforced_nu1_eta1_eps1e-7_N64')
_, i, j = np.intersect1d(np.round(a['t'], 3), np.round(b['t'], 3), return_indices=True); k = a['t'][i] <= 60
print('  largest relative difference of W2 for t <= 60: %.1e' % np.max(abs(a['W2'][i][k] / 1e-3 / (b['W2'][j][k] / 1e-7) - 1)))
print('  final ||ubar_1|| relative to its linear value: %.4f' % (a['ubar1_L2'][-1] / (1e-3 * np.pi / np.sqrt(2))))

for e, N in (('0.001', 64), ('0.02', 128), ('0.2', 128), ('1', 128), ('5', 256)):
    r = Run('set1_unforced_nu1_eta1_eps%s_N%d' % (e, N)); y = r['ubar1_L2'][(r['t'] >= 80) & (r['t'] <= 1000)]
    print('  eps=%s: largest relative change of ||ubar_1|| for t >= 80: %.0e' % (e, np.ptp(y) / y[-1]))

print('Section 6.1, interchanged data, eps=1e-4, nu=eta=1: W2 at t=2000 (rounding level)')
print('  N=128: %.1e   N=64: %.1e' % tuple(Run('set1_interchanged_nu1_eta1_eps0.0001_N%d' % N)['W2'][-1] for N in (128, 64)))

print('Section 6.2, second set, interchanged data, eps=3, nu=eta=1: the first and the second steady state')
for N in (192, 256):
    r = Run('set2_interchanged_nu1_eta1_eps3_N%d' % N); print('  N=%d: max|u| = %.2f at t=5000, %.2f at t=%d' % (N, at(r, 'max_u', 5000), r['max_u'][-1], r['t'][-1]))

print('Section 6.3, interchanged data, eps=0.2, t=500: relative L2 difference of theta from N=256')
f = {N: Run('set1_interchanged_nu1_eta1_eps0.2_N%d_mesh' % N).snap[500][0].astype(float) for N in (128, 192, 256)}
for N in (128, 192): print('  N=%d: %.2e' % (N, L2(f[N] - f[256]) / L2(f[256])))

print('Section 6.3, traveling waves for nu != eta: period and measure of theta at the last start time')
D = np.genfromtxt(os.path.join(DATA, 'long_runs', 'traveling_measure.csv'), delimiter=',', names=True)
for nu, eta, e in ((2, 1, 0.6), (1, 1.2, 0.2)):
    for N in (128, 192):
        d = D[(D['nu'] == nu) & (D['eta'] == eta) & (D['epsilon'] == e) & (D['N'] == N)][-1]; print('  nu=%g eta=%g eps=%g N=%d: T = %.2f, measure %.0e' % (nu, eta, e, N, d['fitted_T'], d['measure_theta']))
