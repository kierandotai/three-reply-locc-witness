"""Independent exact check of the three-reply witness.

A separate implementation built from the setup definition in README.md.
It constructs the full 16x16 operator Y with qubit order
(A_data, A_helper, B_data, B_helper) and evaluates every leaf of the
protocol in rational arithmetic. Standard library only.
"""
from decimal import Decimal, getcontext
from fractions import Fraction as Q
from itertools import product

getcontext().prec = 60
p = Q(27456000, 34486157)

# Data-qubit operator on (A_data, B_data): (p/3) Pi_plus - (1-p) Pi_minus
I4 = [[Q(int(i == j)) for j in range(4)] for i in range(4)]
psi_minus = [Q(0), Q(1), Q(-1), Q(0)]                      # |01> - |10>, norm^2 = 2
Pm = [[psi_minus[i] * psi_minus[j] / 2 for j in range(4)] for i in range(4)]
F = [[(p / 3) * (I4[i][j] - Pm[i][j]) - (1 - p) * Pm[i][j] for j in range(4)] for i in range(4)]
chi = [Q(4, 5), Q(0), Q(0), Q(3, 5)]                       # on (A_helper, B_helper)
X = [[chi[i] * chi[j] for j in range(4)] for i in range(4)]


def idx(af, ar, bf, br):
    return af * 8 + ar * 4 + bf * 2 + br


Y = [[Q(0)] * 16 for _ in range(16)]
for af, ar, bf, br, af2, ar2, bf2, br2 in product(range(2), repeat=8):
    Y[idx(af, ar, bf, br)][idx(af2, ar2, bf2, br2)] = F[af * 2 + bf][af2 * 2 + bf2] * X[ar * 2 + br][ar2 * 2 + br2]
assert sum(Y[i][i] for i in range(16)) == 2 * p - 1


def proj(x):
    n = sum(Q(a) * Q(a) for a in x)
    return [[Q(x[i]) * Q(x[j]) / n for j in range(4)] for i in range(4)]


def add(A, B, s=1):
    return [[A[i][j] + s * B[i][j] for j in range(4)] for i in range(4)]


def mul(A, B):
    return [[sum(A[i][k] * B[k][j] for k in range(4)) for j in range(4)] for i in range(4)]


def flip(A):
    """Conjugate a local operator by X on the data qubit (local index = data*2 + helper)."""
    perm = [2, 3, 0, 1]
    return [[A[perm[i]][perm[j]] for j in range(4)] for i in range(4)]


def tr_Y(A, B):
    """Tr[Y (A tensor B)] with A on Alice's two qubits and B on Bob's."""
    t = Q(0)
    for a, b, a2, b2 in product(range(4), repeat=4):
        if A[a2][a] and B[b2][b]:
            t += Y[a * 4 + b][a2 * 4 + b2] * A[a2][a] * B[b2][b]
    return t


def is_projector(A):
    return mul(A, A) == A and all(A[i][j] == A[j][i] for i in range(4) for j in range(4))


ZERO = [[Q(0)] * 4 for _ in range(4)]
q0, q1 = [80, -33, 0, 0], [0, 0, 33, 80]
u = [Q(2289, 6161), Q(5720, 6161)]
v = [Q(-15336, 16705), Q(6623, 16705)]

E0 = add(proj(q0), proj(q1))                               # Alice's first effect, bit 0
Mp, Mm = proj(u + v), proj(u + [-x for x in v])            # Bob's replies + and -
Ms = add(add(I4, Mp, -1), Mm, -1)                          # Bob's reply *
Np = proj([73 * a + 75 * b for a, b in zip(q0, q1)])       # Alice guesses singlet after +
Nm = proj([73 * a - 75 * b for a, b in zip(q0, q1)])       # Alice guesses singlet after -

# Feasibility
assert all(is_projector(A) for A in (E0, Mp, Mm, Ms))
assert mul(Mp, Mm) == ZERO and add(add(Mp, Mm), Ms) == I4  # Bob: three outcomes, complete
assert mul(E0, Np) == Np and mul(E0, Nm) == Nm             # Alice's final effects lie inside E0
E1 = flip(E0)
assert add(E0, E1) == I4                                   # bit 1 effect is I - E0

branches = [
    (E0, [(Mp, Np), (Mm, Nm), (Ms, None)]),
    (E1, [(flip(Mp), flip(Np)), (flip(Mm), flip(Nm)), (flip(Ms), None)]),
]
triplet_side = singlet_side = Q(0)
for E, leaves in branches:
    for M, N in leaves:
        neg = tr_Y(N, M) if N else Q(0)
        singlet_side += neg
        triplet_side += tr_Y(E, M) - neg
assert triplet_side + singlet_side == 2 * p - 1            # leaves cover the identity
L3 = triplet_side - singlet_side


def dec(q):
    return Decimal(q.numerator) / Decimal(q.denominator)


a, b = (4 * p - 3) / 6, (3 - 2 * p) / 6
radical = 4 * (b * b * Q(24, 25) ** 2 + a * a * Q(7, 25) ** 2)   # (L1 - 2p/3)^2
d = L3 - 2 * p / 3
assert d > 0 and d * d > radical                           # exact: L3 > L1
floor = Q(3, 4000000)
assert d - floor > 0 and (d - floor) ** 2 > radical        # exact: L3 - L1 > 3/4000000
assert L3 == Q(367674813398461842274026218045492, 374581874587669394077933662825625)

L1 = dec(2 * p / 3) + dec(radical).sqrt()
print("L3 exact =", L3)
print("L3       =", dec(L3))
print("L1       =", L1)
print("gain     =", dec(L3) - L1)
print("all exact checks passed")
