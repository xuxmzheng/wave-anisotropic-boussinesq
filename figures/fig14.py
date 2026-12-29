"""Figure 14: bounded oscillation. Second set, interchanged data, nu=eta=0.5, eps=15, N=256: fields of a separate run to t=600."""
from common import *
f, A = snapshots(Run('set2_interchanged_nu0.5_eta0.5_eps15_N256_snaps'), (350, 410, 520, 550), vmin=-17, vmax=17, scale=120)
save(f, 'fig14')
