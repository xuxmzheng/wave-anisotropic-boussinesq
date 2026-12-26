"""Figure 14: bounded oscillation. Second set, incompatible data, nu=eta=0.5, eps=15, N=256: fields."""
from common import *
f, A = snapshots(Run('set2_incompatible_nu0.5_eta0.5_eps15_N256'), (9250, 9500, 9750, 10000), vmin=-15, vmax=15, scale=120)
save(f, 'fig14')
