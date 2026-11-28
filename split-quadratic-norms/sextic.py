"""Certify the quadratic norm indices for split s through 1000 in the first sextic layer."""

from fractions import Fraction
from math import isqrt

LIMIT = 1000


def evaluate(coefficients, x):
    y = 0
    for c in reversed(coefficients):
        y = x*y+c
    return y


def parity_span(vectors):
    span = {0}
    for vector in vectors:
        span |= {v ^ vector for v in span}
    return span


def bits(values):
    return sum((value % 2) << j for j, value in enumerate(values))


def square_bit(a, p):
    value = pow(a % p, (p-1)//2, p)
    assert value in (1, p-1)
    return int(value != 1)


class Ring:
    def __init__(self, polynomial):
        self.polynomial = polynomial
        self.degree = len(polynomial)-1
        assert polynomial[-1] == 1
        self.one = self.reduce([1])
        self.x = self.reduce([0, 1])

    def reduce(self, values):
        d = self.degree
        values = list(values) + [0]*max(0, d-len(values))
        for i in range(len(values)-1, d-1, -1):
            for j in range(d):
                values[i-d+j] -= values[i]*self.polynomial[j]
        return values[:d]

    def mul(self, left, right):
        product = [0]*(2*self.degree-1)
        for i, a in enumerate(left):
            for j, b in enumerate(right):
                product[i+j] += a*b
        return self.reduce(product)

    def eval(self, coefficients, arg):
        result = [0]*self.degree
        for coefficient in reversed(coefficients):
            result = self.mul(result, arg)
            result[0] += coefficient
        return result


def prime_rows():
    for p in range(3, LIMIT+1, 4):
        if p % 9 not in (1, 8) or any(p % d == 0 for d in range(2, isqrt(p)+1)):
            continue
        roots = [x for x in range(p) if (x**3 - 3*x + 1) % p == 0]
        assert len(roots) == 3
        a = roots[0]
        b = (a**4 - 4*a*a + 2) % p
        c = (b**4 - 4*b*b + 2) % p
        assert {a, b, c} == set(roots)
        yield p, [a, b, c]


def check(s, roots, data):
    assert data["pari"] == [2, 15, 4] and data["s"] == s
    assert data["bnfcertify"] == [1, 1] and data["class_numbers"][0] == 1
    assert data["relative_discriminant_norm"] == 3*s**3
    assert data["discriminants"] == [81, 81**2 * 3*s**3]
    assert data["base_poly"] == [1, -3, 0, 1]
    base = Ring(data["base_poly"])
    field = Ring(data["sextic_poly"])
    t, sqrt, tau = ([Fraction(v) for v in data[name]] for name in
                    ("t_in_sextic", "sqrt_in_sextic", "tau_on_sextic_primitive"))
    zero = [0]*6
    assert field.eval(data["base_poly"], t) == zero
    assert field.mul(sqrt, sqrt) == field.reduce([3*s])
    assert field.eval(data["sextic_poly"], tau) == zero and field.eval(tau, tau) == field.x
    assert field.eval(t, tau) == t and field.eval(sqrt, tau) == [-x for x in sqrt]
    assert tau != field.x

    norms = data["quadratic_norms_in_base_power_basis"]
    coords = data["quadratic_norms_in_base_signed_unit_basis"]
    assert len(norms) == len(coords) == len(data["sextic_units"]) == 6
    for raw_u, norm, coord in zip(data["sextic_units"], norms, coords, strict=True):
        u = [Fraction(c) for c in raw_u]
        assert field.mul(u, field.eval(u, tau)) == field.eval(norm, t)
        assert len(coord) == 3 and coord[-1] in (0, 1)
        lhs = base.reduce([(-1)**coord[-1]])
        rhs = norm
        for exp, epsilon in zip(coord[:-1], data["base_units"], strict=True):
            for _ in range(abs(exp)):
                if exp >= 0:
                    lhs = base.mul(lhs, epsilon)
                else:
                    rhs = base.mul(rhs, epsilon)
        assert lhs == rhs

    places = [(3, 2)] + [(s, r) for r in roots]
    signed_basis = data["base_units"] + [[-1, 0, 0]]
    local_rows = [[square_bit(evaluate(u, r), p) for u in signed_basis] for p, r in places]
    elt_kernel = {x for x in range(8) if all((x & bits(row)).bit_count() % 2 == 0 for row in local_rows)}
    norm_span = parity_span(bits(col) for col in coords)
    assert norm_span <= elt_kernel
    for norm in norms:
        assert all(square_bit(evaluate(norm, r), p) == 0 for p, r in places)
    i_elt = 8//len(elt_kernel)
    i_unit = 8//len(norm_span)
    hF = data["class_numbers"][1]
    assert hF % (8//i_elt) == hF % (8//i_unit) == 0
    return {**data, "roots_gamma_order": roots, "b_local_nonsquare_bits_at_s": [square_bit(-r, s) for r in roots],
            "local_rows_in_base_signed_basis": local_rows,
            "element_norm_classes_mod_squares": sorted(elt_kernel), "unit_norm_classes_mod_squares": sorted(norm_span),
            "witness_classes_mod_squares": sorted(elt_kernel-norm_span), "unit_norm_image_rank": len(norm_span).bit_length()-1,
            "element_local_character_rank": i_elt.bit_length()-1, "element_norm_index": i_elt,
            "unit_norm_index": i_unit, "element_vs_unit_index": i_unit//i_elt,
            "ordinary_ambiguous_order": 8//i_elt, "strongly_ambiguous_order": 8//i_unit}
