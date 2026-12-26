"""Tables 4 and 5 (and the numerical columns of Table 1): type of long-time behavior of every run with nu = eta.

The type is decided from the last 200 time units of W2, ||u_2||_H1 and theta at three fixed points:
  ||u_2||_H1 decays to zero                     stratification        (rate: slope of log W2 on [100,300])
  W2 constant, theta constant at the points     non-stratified equilibrium
  W2 constant, theta periodic at the points     traveling wave        (T: period of theta at the points)
  W2 periodic with period P, theta repeats      periodic              (T = P)
  W2 periodic with period P, theta does not     relative periodic
  otherwise                                     bounded oscillation
The two cases eps=0.2 and 0.6 of the first set with nu=eta=1 use the runs to t=100000 (data/long_runs)."""
from common import *
import csv


def fourier_residual(t, y, P, H=12):
    """relative residual of the least-squares fit of y by a Fourier series with period P"""
    p = 2 * np.pi * np.outer(t - t[0], np.arange(1, H + 1)) / P; M = np.hstack([np.ones((len(t), 1)), np.cos(p), np.sin(p)])
    c = np.linalg.lstsq(M, y, rcond=None)[0]; return np.sqrt(np.mean((M @ c - y)**2)) / np.std(y)


def period(t, y, tol=0.02):
    """shortest P for which y is periodic, and the residual; None if there is none"""
    n = 16 * len(t); s = np.abs(np.fft.rfft((y - y.mean()) * np.hanning(len(y)), n)); f0 = np.fft.rfftfreq(n, t[1] - t[0])[1 + np.argmax(s[1:])]
    for m in range(1, 7):                                # the strongest frequency is a multiple m of 1/P
        P = m / f0; w = 0.4 * P * P / (t[-1] - t[0])
        for _ in range(9):
            g = np.linspace(P - w, P + w, 17); P = g[np.argmin([fourier_residual(t, y, x) for x in g])]; w /= 5
        r = fourier_residual(t, y, P)
        if r < tol and P < 0.7 * (t[-1] - t[0]): return P, r
    return None


def classify(run):
    t = run['t']; u2, W = run['u2_H1'], run['W2']; m = t >= t[-1] - 200 + 1e-6; e = t < t[-1] - 200
    if u2[m].max() < 1e-3 * u2[t >= 10].max():
        q = (t >= 100) & (t <= 300); return 'Stratification', -np.polyfit(t[q], np.log(W[q]), 1)[0] if q.sum() > 5 else np.nan
    tt = t[0] + np.arange(int(m.sum())) * 0.2 + t[m][0] - t[0]; W, X = W[m], run.tracking[m]
    if np.ptp(W) < 1e-3 * W.mean():
        if np.ptp(X, axis=0).max() < 1e-3 * abs(X).max(): return 'Non-stratified equilibrium', np.nan
        return 'Traveling wave', period(tt, X[:, np.argmax(np.ptp(X, axis=0))])[0]
    p = period(tt, W)
    if p is None: return 'Bounded oscillation', np.nan
    same = max(fourier_residual(tt, X[:, j], p[0]) for j in range(3)) < 0.02
    return ('Periodic' if same else 'Relative periodic'), p[0]


def main():
    R = [r for r in csv.DictReader(open(os.path.join(ROOT, 'runs', 'runs.csv'))) if r['nu'] == r['eta'] and r['incompatible'] == '1' and ('table4' in r['used_for'] or 'table5' in r['used_for'])]
    trav = np.genfromtxt(os.path.join(DATA, 'long_runs', 'traveling_measure.csv'), delimiter=',', names=True)
    rel = np.genfromtxt(os.path.join(DATA, 'long_runs', 'relative_periodic_eps0.6.csv'), delimiter=',', names=True)
    for s in ('1', '2'):
        print('\nTable %s (%s set of initial values)\n%-8s %-7s %-4s %-7s %s' % ('45'[int(s) - 1], ('first', 'second')[int(s) - 1], 'epsilon', 'nu=eta', 'N', 't_end', 'type'))
        for r in sorted((r for r in R if r['data_set'] == s), key=lambda r: (float(r['epsilon']), -float(r['nu']), int(r['N']))):
            N = int(r['N'])
            if r['name'].endswith('_long') and r['epsilon'] == '0.2':
                d = trav[(trav['nu'] == 1) & (trav['eta'] == 1) & (trav['N'] == N)]; k, v = 'Traveling wave', d['fitted_T'][-1]
            elif r['name'].endswith('_long'): k, v = 'Relative periodic', rel['P'][rel['N'] == N][-1]
            else: k, v = classify(Run(r['name']))
            q = {'Stratification': 'W2 ~ exp(-%.4f t)', 'Traveling wave': 'T = %.2f', 'Periodic': 'T = %.4f', 'Relative periodic': 'P = %.4f'}.get(k)
            if k == 'Stratification' and float(r['epsilon']) > 1e-4: q = None      # the rate is given in the table for small data only
            print('%-8s %-7s %-4d %-7s %s%s' % (r['epsilon'], r['nu'], N, r['TMAX'], k, ', ' + q % v if q else ''))


if __name__ == '__main__': main()
