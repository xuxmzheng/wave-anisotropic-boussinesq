"""Does the velocity repeat with the same period P and shift s as the temperature?

  python3 velocity_check.py run_folder P [s/(2 pi)]      without the last value there is no shift (periodic case)

For the first saved window it finds the P (and s) that minimize the mismatch of theta over start times 0.02 apart in 6 time units,
and prints the relative mismatch  max ||f(t+P, x1+s, x2) - f(t, x1, x2)|| / max ||f(t)||  of f = theta and of f = u at this P and s.
f(t+P) between saved states: six-point Lagrange interpolation in time. The shift is applied to the Fourier coefficients."""
import sys
import numpy as np
from states import read_states, modes, golden, measure_files

LENGTH, STEP = 6, 0.02


def interpolate(a, t, x):
    h = t[1] - t[0]; i = min(max(int(np.floor((x - t[0]) / h)) - 2, 0), len(t) - 6); y = (x - t[i]) / h
    c = [np.prod([(y - n) / (m - n) for n in range(6) if n != m]) for m in range(6)]
    return np.tensordot(c, a[i:i + 6], 1)


if __name__ == '__main__':
    P = float(sys.argv[2]); shift = len(sys.argv) > 3; s = 2 * np.pi * float(sys.argv[3]) if shift else 0.
    t, w, theta, N = read_states(measure_files(sys.argv[1])[0]); k1, k2, qi, wt = modes(w.shape[2] - 1); h = t[1] - t[0]
    velocity = [1j * k2 * qi * w, -1j * k1 * qi * w]
    start = np.arange(0, int(round(LENGTH / h)) + 1, int(round(STEP / h)))

    def norms(fields, P, s):
        """L2 norms of the difference and of the field at all start times"""
        e = np.exp(1j * k1 * s); d = np.zeros(len(start)); n = np.zeros(len(start))
        for f in fields:
            for m, i in enumerate(start):
                d[m] += np.sum(wt * abs(interpolate(f, t, t[i] + P) * e - f[i])**2); n[m] += np.sum(wt * abs(f[i])**2)
        return np.sqrt(d), np.sqrt(n)

    total = lambda P, s: np.sum(norms([theta], P, s)[0]**2)
    for _ in range(3):
        P = golden(lambda x: total(x, s), P - 1e-2, P + 1e-2, 40)
        if shift: s = golden(lambda x: total(P, x), s - 2e-3, s + 2e-3, 40)
    print('N=%d  window %g to %g  P=%.6f  s/(2pi)=%.7f' % (N, t[0], t[0] + LENGTH, P, s / (2 * np.pi)))
    for name, f in (('theta', [theta]), ('u', velocity)): d, n = norms(f, P, s); print('  relative mismatch of %-5s %.1e' % (name, d.max() / n.max()))
