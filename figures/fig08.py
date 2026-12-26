"""Figure 8: the traveling wave over one period at late times, eps=0.2, nu=eta=1, N=256."""
from common import *
r = Run('set1_incompatible_nu1_eta1_eps0.2_N256_long'); T = (99900, 99917, 99934, 99951)
f, A = snapshots(r, T, vmin=-6.98, vmax=4.02, scale=45)
# "front": the crest of the upper contour theta = -0.485, followed with the wave speed 2 pi/50.82 from the first picture
n = r.snap[T[0]][0].shape[0]; x = 2 * np.pi * np.arange(n) / n; up = np.where(x > np.pi)[0]
for j, t in enumerate(T):
    th = r.snap[t][0]; h = np.array([x[up][np.argmin(abs(th[i, up] + 0.485))] for i in range(n)])
    if j == 0: x0 = x[np.argmax(h)]
    xc = (x0 - 2 * np.pi / 50.82 * (t - T[0])) % (2 * np.pi); y = h[int(round(xc / (2 * np.pi) * n)) % n]; xm = min(max(xc, 0.7), 2 * np.pi - 0.7)
    A[0, j].annotate('', xy=(xm - 0.5, y), xytext=(xm + 0.5, y), arrowprops=dict(arrowstyle='simple,head_width=0.4,head_length=0.35,tail_width=0.14', fc='white', ec='black', lw=0.6))
    A[0, j].text(xm, y - 0.25, 'front', fontsize=7, ha='center', va='top')
save(f, 'fig08')
