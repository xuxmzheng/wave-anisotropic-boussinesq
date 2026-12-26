"""Compare a new run with the stored data:  python3 compare.py NEW.npz NAME     (NEW.npz is written by collect.py NAME NEW.npz)
Prints, for each column, the largest difference over the common times, relative to the largest stored value."""
import os, sys
import numpy as np
a = np.load(sys.argv[1]); b = np.load(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'data', 'runs', sys.argv[2] + '.npz'))
A, B = a['norms'].astype(float), b['norms'].astype(float); T, i, j = np.intersect1d(np.round(A[:, 0], 3), np.round(B[:, 0], 3), return_indices=True)
print('%d common times, up to t = %g' % (len(T), T[-1]))
for k, c in enumerate(b['columns']):
    if k: print('  %-26s %.1e   last values: %.5g (new) %.5g (stored)' % (c, np.max(abs(A[i, k] - B[j, k])) / abs(B[:, k]).max(), A[i[-1], k], B[j[-1], k]))
