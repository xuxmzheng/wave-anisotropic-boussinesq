"""Figure 12: relative periodic solution. First set, interchanged data, nu=eta=1, eps=0.6, N=192: fields."""
from common import *
f, A = snapshots(Run('set1_interchanged_nu1_eta1_eps0.6_N192_early'), (512, 513, 514, 515))
save(f, 'fig12')
