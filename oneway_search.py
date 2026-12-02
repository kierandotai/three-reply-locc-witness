"""Numeric sanity check of the one-way benchmark L1.

Maximizes sum_k || Tr_A[(A_k tensor I) Y] ||_1 over rank-one POVMs {A_k}
on Alice's two qubits (Bob then decides optimally). The setup is symmetric
under exchange of the parties, so one direction is enough. This is a
search, not a proof: it can only fail to find a better one-way protocol.

Usage: python oneway_search.py [seed]      (needs numpy and scipy)
"""
import sys

import numpy as np
from scipy.optimize import minimize

p = 27456000 / 34486157
psi = np.array([0, 1, -1, 0]) / np.sqrt(2)
Pm = np.outer(psi, psi)
F = (p / 3) * (np.eye(4) - Pm) - (1 - p) * Pm
chi = np.array([4, 0, 0, 3]) / 5
X = np.outer(chi, chi)
# Y indexed as (A, B, A', B') with local index = data*2 + helper
Y = np.einsum("abcd,efgh->aebfcgdh", F.reshape(2, 2, 2, 2), X.reshape(2, 2, 2, 2)).reshape(4, 4, 4, 4)
L1 = 2 * p / 3 + 2 * np.sqrt(((3 - 2 * p) / 6) ** 2 * (24 / 25) ** 2 + ((4 * p - 3) / 6) ** 2 * (7 / 25) ** 2)
L3 = 0.9815606102222360


def value(params, n):
    W = (params[: 4 * n] + 1j * params[4 * n :]).reshape(n, 4)
    w, U = np.linalg.eigh(W.conj().T @ W)
    if w.min() < 1e-12:
        return 0.0
    V = W @ (U * w**-0.5) @ U.conj().T            # rows a_k with sum_k |a_k><a_k| = I
    R = np.einsum("kj,ibjc,ki->kbc", V, Y, V.conj())
    R = (R + R.conj().transpose(0, 2, 1)) / 2
    return -np.abs(np.linalg.eigvalsh(R)).sum()


rng = np.random.default_rng(int(sys.argv[1]) if len(sys.argv) > 1 else 1)
best = -1.0
opts = {"maxiter": 3000, "ftol": 1e-16, "gtol": 1e-11}
for n, starts in ((4, 40), (5, 20), (6, 20), (8, 15), (12, 6), (16, 4)):
    for _ in range(starts):
        res = minimize(value, rng.normal(size=8 * n), args=(n,), method="L-BFGS-B", options=opts)
        res = minimize(value, res.x, args=(n,), method="L-BFGS-B", options=opts)
        best = max(best, -res.fun)
    print(f"outcomes={n:2d}  best one-way so far {best:.13f}  minus L1 {best - L1:+.2e}", flush=True)
print(f"L1 = {L1:.13f}; three-reply witness minus L1 = {L3 - L1:+.2e}")
