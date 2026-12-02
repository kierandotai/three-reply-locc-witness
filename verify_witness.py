"""Exact witness using rank-one expansions and contraction of the shared pair."""
from decimal import Decimal, localcontext
from fractions import Fraction as Q
from itertools import product
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
data = json.loads((HERE / "witness.json").read_text())
p = Q(*data["triplet_prior"])
a, b = (4*p-3)/6, (3-2*p)/6
r0, r1, denominator = data["resource_schmidt_vector"]
resource = [Q(r0, denominator), Q(r1, denominator)]
assert sum(r*r for r in resource) == 1
q0, q1 = data["alice_rank_one_supports_branch_0"]
h0, h1 = data["alice_readout_coefficients_for_plus_and_minus"]
u0, u1, du = data["bob_resource_u"]
v0, v1, dv = data["bob_resource_v"]
u, v = [Q(u0, du), Q(u1, du)], [Q(v0, dv), Q(v1, dv)]
assert sum(x*x for x in u) == sum(x*x for x in v) == 1


def dot(x, y):
    return sum(a*b for a, b in zip(x, y, strict=True))


def flipped(x):
    return x[2:] + x[:2]


def projector_trace(x, y):
    # W retains the two fragment indices after contracting the resource.
    w = [[sum(resource[r] * x[2*i+r] * y[2*j+r] for r in range(2))
          for j in range(2)] for i in range(2)]
    support = a * sum(w[i][j]**2 for i, j in product(range(2), repeat=2))
    swap = b * sum(w[i][j]*w[j][i] for i, j in product(range(2), repeat=2))
    return (support + swap) / (dot(x, x)*dot(y, y))


basis = [[int(i == j) for i in range(4)] for j in range(4)]
assert all(dot(x, y) == 0 for x, y in [
    (q0, q1), (q0, flipped(q0)), (q0, flipped(q1)), (q1, flipped(q0)),
    (q1, flipped(q1)), (flipped(q0), flipped(q1)),
])
assert dot(q0, q0) > 0 and dot(q1, q1) > 0
assert dot(u+v, u+[-x for x in v]) == 0

leaves = []
for branch in range(2):
    exchange = flipped if branch else list
    alice_support = [exchange(q0), exchange(q1)]
    label_vectors = []
    for sign in (1, -1):
        readout = exchange([h0*x + sign*h1*y for x, y in zip(q0, q1, strict=True)])
        bob = exchange(u + [sign*x for x in v])
        label_vectors.append(bob)
        neg = projector_trace(readout, bob)
        pos = sum(projector_trace(x, bob) for x in alice_support) - neg
        assert neg < 0 < pos
        leaves.append((neg, pos))

    # Bob's last effect is the orthogonal complement of the first two.
    # Alice assigns that label wholly to the positive sign.
    complement = sum(projector_trace(x, y) for x in alice_support for y in basis)
    complement -= sum(projector_trace(x, y) for x in alice_support for y in label_vectors)
    assert complement > 0
    leaves.append((Q(0), complement))

trace = 2*p-1
assert sum(sum(row) for row in leaves) == trace
score = sum(pos-neg for neg, pos in leaves)
gap_floor = Q(*data["certified_gain_floor"])
positive = score-2*p/3-gap_floor
radical = 4*(b*b*Q(24, 25)**2 + a*a*Q(7, 25)**2)
square_slack = positive**2-radical
assert positive > 0 and square_slack > 0

with localcontext() as ctx:
    ctx.prec = 50
    def decimal(q):
        return Decimal(q.numerator) / Decimal(q.denominator)
    benchmark = decimal(2*p/3) + decimal(radical).sqrt()
    print(json.dumps({
        "signed_leaf_traces": [[str(q) for q in row] for row in leaves],
        "score_exact": str(score),
        "score_decimal": str(decimal(score)),
        "one_way_decimal": str(benchmark),
        "gap_decimal": str(decimal(score)-benchmark),
        "certified_gap_strictly_above": str(gap_floor),
        "positive_comparison_term": str(positive),
        "strict_square_slack": str(square_slack),
    }, indent=2))
