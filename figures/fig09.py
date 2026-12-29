"""Figure 9: periodic solution. Second set, interchanged data, nu=eta=1, eps=7, N=256: fields."""
from common import *
f, A = snapshots(Run('set2_interchanged_nu1_eta1_eps7_N256'), (1000, 1001, 1004, 1005))
for a in A[0]: a.annotate('', xy=(0.52 * 2 * np.pi, 0.2 * 2 * np.pi + 0.9), xytext=(0.52 * 2 * np.pi, 0.2 * 2 * np.pi), arrowprops=dict(arrowstyle='simple,head_width=0.4,head_length=0.35,tail_width=0.14', fc='white', ec='black', lw=0.6))
save(f, 'fig09')
