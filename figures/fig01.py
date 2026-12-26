"""Figure 1: the generators theta_0 (first and second set) and u_0 of the initial values."""
from common import *
x = np.linspace(0, 2 * np.pi, 256); X, Y = np.meshgrid(x, x, indexing='ij'); m = 205 / 36
g = m - sum(4 / n**2 * np.cos(n * x) for n in range(1, 5))
theta1 = np.outer(g, g) - m**2
theta2 = np.exp(np.sin(X)) * np.cos(Y)
u1 = np.sin(3 * X)**2 * np.sin(6 * Y); u2 = -np.sin(6 * X) * np.sin(3 * Y)**2
f, A = plt.subplots(1, 3, figsize=(6.5, 1.7), layout='constrained')
field(A[0], theta1, r'$\theta_0$, first set'); field(A[1], theta2, r'$\theta_0$, second set'); quiver(A[2], u1, u2, '$u_0$', step=6, scale=40)
for a in A: a.set_xticks([0, 2, 4, 6]); a.set_yticks([0, 2, 4, 6])
label(A, 'abc')
L2 = lambda v: 2 * np.pi * np.sqrt(np.mean(v[:-1, :-1]**2))
print('  range of theta_0: first set [%.1f, %.1f], second set [%.2f, %.2f];  max|u_0| = %.3f' % (theta1.min(), theta1.max(), theta2.min(), theta2.max(), speed(u1, u2)))
print('  first set: ||theta_0|| = %.1f, ||u_0|| = %.2f' % (L2(theta1), np.hypot(L2(u1), L2(u2))))
save(f, 'fig01')
