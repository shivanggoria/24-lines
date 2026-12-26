"""Is there a small move that improves the 24 lines? Needs: pip install numpy scipy

Each pair has a gradient: the direction that pushes its overlap up fastest. If the gradients
span every direction the lines can move in, and some strictly positive mix of them cancels,
then any small move (other than turning the whole arrangement) pushes some pair up.
Done in floating point, so this is numerical evidence, not a proof.
"""
from pathlib import Path
import numpy as np
from scipy.optimize import linprog

n, d = 24, 6
v = np.array((Path(__file__).parent / "data/6x24.txt").read_text().split(), float)
X = v[:n * d].reshape(n, d) + 1j * v[n * d:].reshape(n, d)
X /= np.linalg.norm(X, axis=1)[:, None]
rows = []
for i in range(n):
    for j in range(i):
        c = np.vdot(X[i], X[j])
        g = np.zeros((n, d), complex)
        g[i] = X[j] * np.conj(c) - abs(c) ** 2 * X[i]
        g[j] = X[i] * c - abs(c) ** 2 * X[j]
        rows.append(np.concatenate([g.real.ravel(), g.imag.ravel()]))
A = np.array(rows)
m, k = A.shape
free = 2 * n * (d - 1) - (d * d - 1)
rank = int((np.linalg.svd(A, compute_uv=False) > 1e-9).sum())
best = linprog(np.r_[np.zeros(m), -1],
               A_eq=np.r_[np.c_[A.T, np.zeros(k)], [np.r_[np.ones(m), 0]]], b_eq=np.r_[np.zeros(k), 1],
               A_ub=np.c_[-np.eye(m), np.ones(m)], b_ub=np.zeros(m), bounds=[(None, None)] * (m + 1), method="highs")
print(f"ways to move the lines, turning the whole set aside: {free}")
print(f"directions the {m} gradients span:                  {rank}")
print(f"smallest weight in the cancelling mix:               {best.x[-1]:.6f} (must be above 0)")
print("locally optimal, numerically" if rank == free and best.x[-1] > 1e-6 else "not shown")
