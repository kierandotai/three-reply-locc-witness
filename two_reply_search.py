"""Numeric stress test of the two-reply bound.

Model: Alice makes a binary first measurement {E, I-E} and sends the bit,
Bob answers with a binary measurement that may depend on the bit, and Alice
then decides optimally. The score is
    sum_i sum_k || sqrt(E_i) Tr_B[(I tensor B_ik) Y] sqrt(E_i) ||_1 .
Starts are seeded near projectors of random rank so the search does not sit
on the flat "always guess triplet" solution. This is a search, not a proof:
it can only fail to find a two-reply protocol above the bound.

Usage: python two_reply_search.py [seed] [starts]      (needs numpy and scipy)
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
Y = np.einsum("abcd,efgh->aebfcgdh", F.reshape(2, 2, 2, 2), X.reshape(2, 2, 2, 2)).reshape(4, 4, 4, 4)
L1 = 2 * p / 3 + 2 * np.sqrt(((3 - 2 * p) / 6) ** 2 * (24 / 25) ** 2 + ((4 * p - 3) / 6) ** 2 * (7 / 25) ** 2)
TRIVIAL = 2 * p - 1
BOUND = 769560587 / 862153925


def effect(x):
    Q, _ = np.linalg.qr((x[:16] + 1j * x[16:32]).reshape(4, 4))
    return Q, np.sin(x[32:36]) ** 2


def trace_norm(M):
    return np.abs(np.linalg.eigvalsh((M + M.conj().T) / 2)).sum()


def value(x):
    Q, s = effect(x[:36])
    total = 0.0
    for i, si in enumerate((s, 1 - s)):
        root = (Q * np.sqrt(si)) @ Q.conj().T
        Qb, sb = effect(x[36 + 36 * i : 72 + 36 * i])
        B = (Qb * sb) @ Qb.conj().T
        for Bk in (B, np.eye(4) - B):
            total += trace_norm(root @ np.einsum("ibjc,cb->ij", Y, Bk) @ root)
    return -total


seed = int(sys.argv[1]) if len(sys.argv) > 1 else 11
starts = int(sys.argv[2]) if len(sys.argv) > 2 else 150
rng = np.random.default_rng(seed)
best, left_trivial = -1.0, 0
for r in range(starts):
    x0 = rng.normal(size=108)
    for off in (32, 68, 104):
        x0[off : off + 4] = rng.integers(0, 2, size=4) * np.pi / 2 + 0.15 * rng.normal(size=4)
    if r % 4 == 0:
        x0[32:36] = 0.1 * rng.normal(size=4)
    res = minimize(value, x0, method="L-BFGS-B", options={"maxiter": 6000, "ftol": 1e-15, "gtol": 1e-10})
    best = max(best, -res.fun)
    left_trivial += -res.fun > TRIVIAL + 1e-9
print(f"starts {starts}, runs that left the trivial solution: {left_trivial}")
print(f"best two-reply score found {best:.10f}")
print(f"derived two-reply bound    {BOUND:.10f}")
print(f"one-way benchmark L1       {L1:.10f}")
