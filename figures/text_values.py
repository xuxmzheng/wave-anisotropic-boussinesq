"""Numbers that the paper gives in the text of Sections 4.1, 5 and 6.3 (first set, nu=eta=1)."""
from common import *
L2 = lambda f: np.sqrt(np.mean(f**2)) * 2 * np.pi
at = lambda r, key, t: r[key][np.argmin(abs(r['t'] - t))]

print('Section 4.1, compatible data: ||ubar_1|| at the end of the run on two meshes (stored in single precision, about 1e-7)')
for e, N1, N2 in (('0.001', 64, 96), ('1', 128, 192), ('5', 256, 192)):
    a, b = (Run('set1_compatible_nu1_eta1_eps%s_N%d' % (e, N))['ubar1_L2'][-1] for N in (N1, N2))
    print('  eps=%-6s N=%d: %.7e   N=%d: %.7e   relative difference %.0e' % (e, N1, a, N2, b, abs(a / b - 1)))

print('Section 5, compatible data, eps=0.001 and the linear solution (run with eps=1e-7, divided by eps)')
a, b = Run('set1_compatible_nu1_eta1_eps0.001_N64'), Run('set1_compatible_nu1_eta1_eps1e-7_N64')
_, i, j = np.intersect1d(np.round(a['t'], 3), np.round(b['t'], 3), return_indices=True); k = a['t'][i] <= 60
print('  largest relative difference of W2 for t <= 60: %.1e' % np.max(abs(a['W2'][i][k] / 1e-3 / (b['W2'][j][k] / 1e-7) - 1)))
print('  final ||ubar_1|| relative to its linear value: %.4f' % (a['ubar1_L2'][-1] / (1e-3 * np.pi / np.sqrt(2))))

print('Section 6.3, incompatible data, eps=0.2, t=500: relative L2 difference of theta from N=256')
f = {N: Run('set1_incompatible_nu1_eta1_eps0.2_N%d_mesh' % N).snap[500][0].astype(float) for N in (128, 192, 256)}
for N in (128, 192): print('  N=%d: %.2e' % (N, L2(f[N] - f[256]) / L2(f[256])))
