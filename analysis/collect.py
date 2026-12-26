"""Reduce a finished run folder to the small file that the figure and table scripts read.

  python3 collect.py NAME [output.npz]        reads runs/NAME, writes data/runs/NAME.npz (or the given file)

norms: columns t, W1, W2, W3, H1 norms of u_1 and u_2, L2 distance of theta from its initial horizontal mean, L2 norm of the
       mean shear, max|u|. About 3000 rows over the run, and all rows of the first 20 and last 200 time units and of the saved windows.
tracking: theta at the points (57,49), (80,98), (121,13) times 2 pi/128, same rows.
snap_*: theta, u_1, u_2 on a 128 x 128 grid (first index x_1) at the times of the file snap_times."""
import glob, os, sys
import numpy as np
from states import read_states, read_text, measure_files, modes

HERE = os.path.dirname(os.path.abspath(__file__))
COLUMNS = ['t', 'W1', 'W2', 'W3', 'u1_H1', 'u2_H1', 'theta_minus_thetabar0_L2', 'ubar1_L2', 'max_u']
SOURCE = [0, 12, 1, 2, 3, 4, 5, 6, 7]                       # their places in the file norms


def physical(a, n=128):
    K = a.shape[1] - 1; q = min(K, n // 2 - 1); F = np.zeros((n, n // 2 + 1), complex)
    for k in range(-q, q + 1): F[k % n, :q + 1] = a[k + K, :q + 1]
    return (np.fft.irfft2(F, (n, n)) * n * n).astype('f4')


def state_at(d, t):
    for f in sorted(glob.glob(os.path.join(d, 'data[0-9]*'))) + [os.path.join(d, 'checkpoint')] + measure_files(d):
        if os.path.exists(f):
            T, w, th, N = read_states(f); i = np.where(abs(T - t) < 1e-6)[0]
            if len(i): return w[i[0]], th[i[0]]
    raise SystemExit('no saved state at t = %g in %s' % (t, d))


if __name__ == '__main__':
    name = sys.argv[1]; d = os.path.join(HERE, '..', 'runs', name); out = sys.argv[2] if len(sys.argv) > 2 else os.path.join(HERE, '..', 'data', 'runs', name + '.npz')
    D = read_text(os.path.join(d, 'norms'), 18); T = read_text(os.path.join(d, 'tracking'), 5); t = D[:, 0]
    k = (t <= 20) | (t >= t[-1] - 200); k[::max(1, len(t) // 3000)] = True
    for f in measure_files(d): x = read_states(f)[0]; k |= (t >= x[0] - 1e-6) & (t <= x[-1] + 1e-6)
    r = dict(columns=np.array(COLUMNS), norms=D[k][:, SOURCE].astype('f4'), tracking=T[k][:, 2:].astype('f4'))
    fn = os.path.join(d, 'snap_times'); s = [float(x) for x in open(fn).read().split()] if os.path.exists(fn) else []
    if s:
        S = [state_at(d, x) for x in s]; k1, k2, qi, _ = modes(S[0][0].shape[1] - 1)
        r.update(snap_t=np.array(s), snap_theta=np.array([physical(b) for a, b in S]), snap_u1=np.array([physical(1j * k2 * qi * a) for a, b in S]), snap_u2=np.array([physical(-1j * k1 * qi * a) for a, b in S]))
    np.savez_compressed(out, **r); print('wrote', os.path.relpath(out), '%.0f KB' % (os.path.getsize(out) / 1e3))
