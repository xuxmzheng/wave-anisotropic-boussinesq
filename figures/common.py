"""Shared by the figure and table scripts: reading data/runs/NAME.npz and the plot styles."""
import os
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")   # small matrices: threads only slow it down
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..')
DATA = os.path.join(ROOT, 'data')
OUT = os.path.join(ROOT, 'output')
os.makedirs(OUT, exist_ok=True)
plt.rcParams.update({'font.family': 'DejaVu Sans', 'mathtext.fontset': 'dejavusans', 'font.size': 7,
                     'axes.titlesize': 8, 'legend.fontsize': 7, 'lines.linewidth': 0.9, 'axes.linewidth': 0.6})
RED, GREEN, BLUE = 'r', '#00cc00', 'b'
BOX = [0, 2 * np.pi, 0, 2 * np.pi]


class Run:
    """r['W2'], r['t'], ... are the columns of norms; r.tracking holds theta at the three sample points."""
    def __init__(self, name):
        d = np.load(os.path.join(DATA, 'runs', name + '.npz'))
        self.columns = list(d['columns']) if 'columns' in d else []
        self.norms = d['norms'].astype(float) if 'norms' in d else None
        self.tracking = d['tracking'].astype(float) if 'tracking' in d else None
        self.snap = {float(t): (d['snap_theta'][i], d['snap_u1'][i], d['snap_u2'][i]) for i, t in enumerate(d['snap_t'])} if 'snap_t' in d else {}

    def __getitem__(self, key):
        return self.norms[:, self.columns.index(key)]


def speed(u1, u2):
    return float(np.sqrt(u1**2 + u2**2).max())


def field(ax, theta, title=None, vmin=None, vmax=None):
    im = ax.imshow(theta.T, origin='lower', extent=BOX, cmap='jet', vmin=vmin, vmax=vmax, aspect='auto', interpolation='bilinear')
    ax.set_xticks([]); ax.set_yticks([])
    for s in ax.spines.values(): s.set_visible(False)
    ax.figure.colorbar(im, ax=ax, fraction=0.06, pad=0.03).ax.tick_params(labelsize=6)
    if title: ax.set_title(title)


def quiver(ax, u1, u2, title=None, step=5, scale=None):
    n = u1.shape[0]; x = 2 * np.pi * np.arange(n)[::step] / n; X, Y = np.meshgrid(x, x, indexing='ij')
    ax.quiver(X, Y, u1[::step, ::step], u2[::step, ::step], color='#0072bd', width=0.004, scale=scale or 14 * speed(u1, u2))
    ax.set_xlim(0, 2 * np.pi); ax.set_ylim(0, 2 * np.pi); ax.set_xticks([]); ax.set_yticks([])
    for s in ax.spines.values(): s.set_visible(False)
    if title: ax.set_title(title)


def snapshots(run, times, **kw):
    """two rows: temperature and velocity at the given times"""
    f, A = plt.subplots(2, len(times), figsize=(6.5, 2.7), layout='constrained')
    for j, t in enumerate(times):
        th, u1, u2 = run.snap[t]
        field(A[0, j], th, 't=%g' % t, kw.get('vmin'), kw.get('vmax')); quiver(A[1, j], u1, u2, 't=%g' % t, scale=kw.get('scale'))
        print('  t=%g  max|u| = %.2f' % (t, speed(u1, u2)))
    return f, A


def tracking(ax, run, lo, hi, points=(0, 1, 2), title='temperature at sample points', lw=0.8):
    t = run['t']; m = (t >= lo) & (t <= hi)
    for p, c in zip((0, 1, 2), (RED, GREEN, BLUE)):
        if p in points: ax.plot(t[m], run.tracking[m, p], color=c, lw=lw)
    ax.set_xlim(lo, hi); ax.set_xlabel('t'); ax.set_title(title)


def w_norms(ax, run, lo, hi, fit, ylim, yticks, band=None, legend=dict(loc='upper right'), title='$W_1, W_2$'):
    """W1 and W2 with the linear fit  W1 = a + b t  on the interval fit. band=(t0, L): for t > t0, where the stored times are
    not evenly spaced and W2 oscillates, W2 is shown by its range over intervals of length L."""
    t = run['t']; W1, W2 = run['W1'], run['W2']; m = (t >= lo) & (t <= hi); q = (t >= fit[0]) & (t <= fit[1])
    ax.semilogy(t[m], W1[m], color=RED, label='$W_1$')
    k = m if band is None else m & (t <= band[0])
    ax.semilogy(t[k], np.where(W2[k] > 0, W2[k], np.nan), color=BLUE, label='$W_2$')
    if band:
        e = np.arange(band[0], hi + 1e-9, band[1]); x, low, high = [], [], []
        for a, b in zip(e[:-1], e[1:]):
            k = (t >= a) & (t <= b)
            if k.any(): x += [a, b]; low += [W2[k].min()] * 2; high += [W2[k].max()] * 2
        ax.fill_between(x, low, high, color=BLUE, lw=0.5)
    num = lambda v: ('%.2g' % v).replace('e+0', 'e')
    b, a = np.polyfit(t[q], W1[q], 1); ax.semilogy(t[m], a + b * t[m], 'm--', label=num(a) + '+' + num(b) + 't'); print('  W1 fit: %.3g + %.3g t' % (a, b))
    ax.set_xlim(lo, hi); ax.set_ylim(*ylim); ax.set_yticks(yticks); ax.minorticks_off(); ax.set_xlabel('t'); ax.set_title(title)
    if legend: ax.legend(fontsize=6, labelspacing=0.2, handlelength=1.5, borderpad=0.3, framealpha=1, **legend)


def label(axes, letters):
    for ax, s in zip(axes, letters): ax.set_title('[%s] ' % s + ax.get_title())


def save(f, name):
    f.savefig(os.path.join(OUT, name + '.png'), dpi=600)
    plt.close(f); print('wrote output/%s.png' % name)
