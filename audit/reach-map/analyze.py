"""Reproduce the parameter map from the audit's accepted coefficient matrices."""

import csv
import hashlib
import json
import os
from pathlib import Path
from tempfile import TemporaryDirectory

import mpmath as mp
import sympy as sp


ROOT = Path(__file__).resolve().parent
SOURCE = ROOT.parent / "nearby-points.json"
Q = sp.Rational
p, t = sp.symbols("p t", real=True)
P0, T0 = Q(27456000, 34486157), Q(3, 4)
P_BOX = (Q(39, 50), Q(13, 16))
T_BOX = (Q(33, 50), Q(81, 100))
BOX_LOW = (0, Q(1, 10000))
BOX_HIGH = (Q(9999, 10000), 1)
LAMBDA = t**2 / (1 + t**2)


def primitive_fraction(expr):
    numerator, denominator = sp.fraction(sp.cancel(expr))
    multiplier, integral = sp.Poly(numerator, p, t).clear_denoms(convert=True)
    content, primitive = integral.primitive()
    denominator = sp.factor(denominator * multiplier / content)
    assert denominator.subs(t, 0) > 0
    assert sp.cancel(denominator / (1 + t**2)**2).is_positive is True
    assert sp.cancel(expr - primitive.as_expr() / denominator) == 0
    return primitive.as_expr(), denominator


def assert_sign(expr, variable, interval, sign):
    """Certify strict sign on a closed interval using exact root counts."""
    lo, hi = interval
    numerator, denominator = sp.fraction(sp.cancel(expr))
    num, den = (sp.Poly(part, variable) for part in (numerator, denominator))
    assert num.count_roots(lo, hi) == 0
    assert den.count_roots(lo, hi) == 0
    assert sp.sign(num.eval(lo) / den.eval(lo)) == sign


def isolate(poly, domain, brackets):
    """Check each simple root and account for every root in the given domain."""
    poly = sp.Poly(poly).sqf_list()[1]
    isolated = []
    for factor, multiplicity in poly:
        for bounds, copies in factor.intervals(inf=Q(domain[0]), sup=Q(domain[1]),
                                               eps=Q(1, 10**21)):
            assert copies == 1 and multiplicity == 1
            isolated.append(bounds)
    isolated.sort()
    assert len(isolated) == len(brackets)
    for (left, right), (lo, hi) in zip(isolated, brackets):
        assert Q(lo) < left <= right < Q(hi)
    return isolated


def decimal(value, digits=19):
    return str(sp.N(value, digits))


def root_record(interval, transform=lambda value: value):
    lo, hi = interval
    return {
        "isolating_interval_rational": [str(transform(lo)), str(transform(hi))],
        "decimal_estimate": decimal(transform((lo + hi) / 2)),
    }


def pair_strength(value):
    return value**2 / (1 + value**2)


def checked_point(label, pv, tv, expected, z, rad, floor=0):
    at = {p: pv, t: tv}
    rad_at = rad.subs(at)
    z_at = z.subs(at) - 3 * floor
    residual = z_at**2 - rad_at
    inside = z_at > 0 and residual > 0
    assert bool(inside) == expected
    if not expected:
        # The chosen exterior checks are strictly below benchmark.
        assert z_at < 0 or residual < 0
    return {
        "point": label, "p": str(pv), "t": str(tv), "lambda": str(pair_strength(tv)),
        "gap_test_threshold": str(floor), "above_threshold": expected,
        "Z_minus_3_threshold": str(z_at), "squared_residual": str(residual),
    }


def write_boundary(path, indices, disc, t_edges):
    a, b, _ = indices
    scale = max(map(abs, sp.Poly(a, t).all_coeffs()))
    with mp.workdps(55):
        av, bv, dv = [
            sp.lambdify(t, expr, "mpmath") for expr in (a / scale, b / scale, disc / scale**2)
        ]
        t_lo, t_hi = [
            mp.findroot(dv, mp.mpf(decimal(sum(interval) / 2, 35)))
            for interval in t_edges
        ]
        with path.open("w", newline="", encoding="utf-8") as stream:
            rows = csv.writer(stream, lineterminator="\n")
            rows.writerow(["t", "lambda", "p_lower", "p_upper"])
            for index in range(1001):
                # Cosine spacing resolves the square-root turn at each tip.
                fraction = (1 - mp.cos(mp.pi * index / 1000)) / 2
                tv = t_lo + (t_hi - t_lo) * fraction
                center = -bv(tv) / (2 * av(tv))
                radius = mp.mpf(0)
                if index not in (0, 1000):
                    radius = mp.sqrt(dv(tv)) / (-2 * av(tv))
                rows.writerow(mp.nstr(value, 22) for value in
                              (tv, pair_strength(tv), center - radius, center + radius))


def main():
    source_bytes = SOURCE.read_bytes()
    data = json.loads(source_bytes)

    def contraction(key):
        matrix = sp.Matrix(data[key]).applyfunc(Q)
        assert matrix.shape == (2, 2) and matrix == matrix.T
        vector = sp.Matrix([1, t])
        return (vector.T * matrix * vector)[0] / (1 + t**2)

    n_i = contraction("negative_trace_identity_coefficients")
    n_f = contraction("negative_trace_swap_coefficients")
    a, b = (4 * p - 3) / 6, (3 - 2 * p) / 6
    assert sp.expand(4 * a + 2 * b) == 2 * p - 1
    score = sp.factor(2 * p - 1 - 2 * (a * n_i + b * n_f))
    z = sp.factor(3 * score - 2 * p)
    r = 2 * t / (1 + t**2)
    rad = (3 - 2 * p)**2 * r**2 + (4 * p - 3)**2 * (1 - r**2)
    f, denom = primitive_fraction(z**2 - rad)
    coeffs = sp.Poly(f, p)
    assert coeffs.degree() == 2 and sp.degree(f, t) == 4
    indices = tuple(coeffs.nth(degree) for degree in (2, 1, 0))
    aa, bb, cc = indices
    disc = sp.expand(bb**2 - 4 * aa * cc)
    disc_primitive = sp.Poly(disc, t).primitive()[1]
    t_roots = isolate(disc_primitive, (0, 1), [
        ("0.00006398", "0.00006400"), ("0.66130", "0.66131"),
        ("0.80643", "0.80644"), ("0.99994", "0.99995"),
    ])
    assert disc.subs(t, 0) > 0
    t_adv = t_roots[1:3]
    for bounds, interval in ((BOX_LOW, t_roots[0]), (T_BOX, t_adv[0]),
                             (T_BOX, t_adv[1]), (BOX_HIGH, t_roots[3])):
        assert bounds[0] < interval[0] <= interval[1] < bounds[1]

    assert_sign(aa, t, (0, 1), -1)
    # For the first discriminant interval, Z at the quadratic vertex is
    # negative. Z cannot cross zero anywhere within its connected F > 0 slice.
    assert_sign(z.subs(p, -bb / (2 * aa)), t, BOX_LOW, -1)
    # The last discriminant interval has F < 0 throughout 0 <= p <= 1.
    assert_sign((2 * aa + bb), t, BOX_HIGH, 1)
    assert_sign(f.subs(p, 1), t, BOX_HIGH, -1)
    # On the central interval, the quadratic vertex and both roots are in
    # the prior box whenever D > 0. Affinity gives Z > 0 throughout the box.
    fp = sp.diff(f, p)
    for endpoint, derivative_sign in zip(P_BOX, (1, -1)):
        assert_sign(fp.subs(p, endpoint), t, T_BOX, derivative_sign)
        assert_sign(f.subs(p, endpoint), t, T_BOX, -1)
        assert_sign(z.subs(p, endpoint), t, T_BOX, 1)
    for endpoint in (0, 1):
        assert_sign(score.subs(p, endpoint) + Q(1, 2), t, (0, 1), 1)

    p_disc = sp.Poly(sp.discriminant(f, t), p).primitive()[1]
    p_adv = isolate(p_disc, P_BOX, [
        ("0.78212", "0.78213"), ("0.81099", "0.81100"),
    ])
    p_slice = isolate(f.subs(t, T0), (0, 1), [
        ("0.7941", "0.79411"), ("0.79825", "0.79826"),
    ])
    t_slice = isolate(f.subs(p, P0), (0, 1), [
        ("0.73956", "0.73957"), ("0.75949", "0.75950"),
    ])
    assert t_adv[0][1] < t_slice[0][0] < t_slice[1][1] < t_adv[1][0]
    assert t_adv[0][1] < T0 < t_adv[1][0]
    assert P_BOX[0] < P0 < P_BOX[1]
    assert f.subs({p: P0, t: Q(749, 1000)}) > 0

    points = []
    for label, variable, fixed, before, after, values in [
        ("fixed t, lower prior edge", p, T0, False, True, ("0.794100", "0.794101")),
        ("fixed t, upper prior edge", p, T0, True, False, ("0.798251", "0.798252")),
        ("fixed p, lower pair edge", t, P0, False, True, ("0.739569", "0.739570")),
        ("fixed p, upper pair edge", t, P0, True, False, ("0.759497", "0.759498")),
    ]:
        for value, expected in zip(values, (before, after)):
            pv, tv = (Q(value), fixed) if variable == p else (fixed, Q(value))
            points.append(checked_point(label, pv, tv, expected, z, rad))

    # Use the sampled peak from the brief as a seed, then certify a global
    # bracket for the peak's gain separately from its numerical location.
    gap = (z - sp.sqrt(rad)) / 3
    peak = sp.nsolve([sp.diff(gap, p), sp.diff(gap, t)], (p, t),
                     ("0.7925", "0.731"), prec=65)
    best_p, best_t = peak
    best_gain = gap.subs({p: best_p, t: best_t})
    lower, upper = Q(80975756, 10**14), Q(80975757, 10**14)
    points.append(checked_point(
        "rational point near numerical peak",
        Q("0.792521434036"), Q("0.731084497035"), True, z, rad, lower,
    ))
    shifted, _ = primitive_fraction((z - 3 * upper)**2 - rad)
    assert_sign(sp.Poly(shifted, p).nth(2), t, T_BOX, -1)
    shifted_disc = sp.Poly(sp.discriminant(shifted, p), t).primitive()[1]
    assert_sign(shifted_disc.as_expr(), t, T_BOX, -1)

    # Bound the stipulated binary-first, two-reply model over the whole box.
    delta = (2 * T_BOX[0] - 1) / (1 + T_BOX[0]**2)
    two_reply_margin = (3 - 4 * P_BOX[1] + (3 - 2 * P_BOX[1]) * delta) / 3
    assert two_reply_margin > 0

    output = {
        "coefficient_input": "../nearby-points.json",
        "coefficient_input_file_sha256": hashlib.sha256(source_bytes).hexdigest(),
        "score": str(score),
        "Z": str(z),
        "radicand": str(sp.factor(rad)),
        "F_integer_polynomial": str(f),
        "F_positive_denominator": str(denom),
        "F_coefficients_in_p_descending_order": [str(expr) for expr in indices],
        "discriminant_in_p_primitive": str(disc_primitive.as_expr()),
        "discriminant_in_p_roots_on_unit_interval": [
            root_record(interval) for interval in t_roots
        ],
        "discriminant_in_t_primitive": str(p_disc.as_expr()),
        "physical_region_box": {
            "p": list(map(str, P_BOX)), "t": list(map(str, T_BOX)),
        },
        "advantage_projection_extrema": {
            "p": [root_record(interval) for interval in p_adv],
            "t": [root_record(interval) for interval in t_adv],
            "lambda": [root_record(interval, pair_strength) for interval in t_adv],
        },
        "at_original_t": {"fixed_t": str(T0), "p": list(map(root_record, p_slice))},
        "at_original_p": {
            "fixed_p": str(P0),
            "t": list(map(root_record, t_slice)),
            "lambda": [root_record(interval, pair_strength) for interval in t_slice],
        },
        "flipped_readout": "Strictly below one-way benchmark across the physical domain.",
        "exact_point_checks": points,
        "peak": {
            "p_numerical": decimal(best_p), "t_numerical": decimal(best_t),
            "lambda_numerical": decimal(pair_strength(best_t)),
            "gain_numerical": decimal(best_gain),
            "strict_global_gain_bracket_rational": [str(lower), str(upper)],
            "upper_bound_shifted_discriminant_in_p_primitive": str(shifted_disc.as_expr()),
        },
        "one_way_minus_two_reply_lower_bound_on_region_rational": str(two_reply_margin),
    }
    (ROOT / "analysis.json").write_text(json.dumps(output, indent=2) + "\n", encoding="utf-8")
    write_boundary(ROOT / "boundary.csv", indices, disc, t_adv)
    with TemporaryDirectory(prefix=".mpl-", dir=ROOT) as config_dir:
        os.environ["MPLCONFIGDIR"] = config_dir
        from plot_map import plot

        plot(ROOT, p, t, z, rad, (P0, T0), (best_p, best_t))
    print("Wrote analysis.json, boundary.csv, werner-reach.png and werner-reach.svg")


if __name__ == "__main__":
    main()
