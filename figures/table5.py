"""Table 5: relative periodic cases. P is computed here from W2 (last 200 time units of each run). The shift s and the
mismatch need the saved states. They are read from data/long_runs/relative_periodic.csv. From a run folder they are computed
by analysis/recurrence.py, or by analysis/velocity_check.py if the states are saved every 0.02 time units or less.
The mismatch includes the error of the interpolation in time, so it is smaller when the states are saved more often."""
from common import *
from tables34 import period
D = np.genfromtxt(os.path.join(DATA, 'long_runs', 'relative_periodic.csv'), delimiter=',', names=True)
print('nu=eta  eps   N    P from W2   | stored: P        s/(2pi)     mismatch   states every')
for d in D:
    N = int(d['N']); nm = 'set1_interchanged_nu%g_eta%g_eps%g_N%d' % (d['nu'], d['nu'], d['epsilon'], N)
    if d['epsilon'] == 0.6: nm = 'set1_interchanged_nu1_eta1_eps0.6_N192_early' if N == 192 else None
    P = '%.4f' % (lambda r: period(r['t'][m := r['t'] >= r['t'][-1] - 200 + 1e-6], r['W2'][m])[0])(Run(nm)) if nm else '-'
    print('%-6g  %-4g  %-4d %-10s  | %.6f  %+.6f  %.1e    %g' % (d['nu'], d['epsilon'], N, P, d['P'], d['s_over_2pi'], d['mismatch'], d['states_saved_every']))
