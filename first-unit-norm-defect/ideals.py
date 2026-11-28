"""Check ideal extension, cubic norms and the short witness using exact arithmetic."""

from collections import defaultdict
from fractions import Fraction
from itertools import permutations
import json
from math import isqrt, prod


def need(condition, message):
    if not condition:
        raise ArithmeticError(message)


def add(*values):
    return tuple(map(sum, zip(*values)))


def scale(coefficient, value):
    return tuple(coefficient * x for x in value)


def mul(left, right):
    a, b = left
    c, d = right
    return (a * c + 321 * b * d, a * d + b * c)


def norm_cubic(coefficients):
    a, b, c = [tuple(map(Fraction, v)) for v in coefficients]
    z = add(a, scale(3, c))
    matrix = ((a, scale(-1, c), scale(-1, b)),
              (b, z, add(scale(3, b), scale(-1, c))), (c, b, z))
    terms = []
    for p in permutations(range(3)):
        sign = (-1)**sum(p[i] > p[j] for i in range(3) for j in range(i + 1, 3))
        terms.append(scale(sign, mul(mul(matrix[0][p[0]], matrix[1][p[1]]),
                                     matrix[2][p[2]])))
    return add(*terms)


def prime(n):
    return n >= 2 and all(n % q for q in range(2, isqrt(n) + 1))


def collect(raw):
    records = defaultdict(list)
    for line in raw.splitlines():
        tag, *fields = line.split("|")
        records[tag].append([json.loads(part) for part in fields])
    return records


def validate(records):
    valid_keys = {"BASE", "CANDIDATE", "THREE_TORSION", "WITNESS", "FIELDS",
                  "GENERATOR_TOWER", "FIELD_NORM_WITNESS", "SHORT_FIELD_NORM_WITNESS",
                  "TERMINAL", "PARI"}
    need(set(records) == valid_keys, "missing or unexpected GP output")
    base = records["BASE"]
    expected = [p for p in range(7, 108, 4) if prime(p)]
    need([row[0] for row in base] == expected, "quadratic search range mismatch")
    need(all(h == prod(cyc) and disc == 3 * s for s, h, cyc, disc in base),
         "quadratic class certificate mismatch")
    candidates = [s for s, h, _, _ in base if h % 3 == 0]
    need(candidates[0] == 107 and dict((s, h) for s, h, _, _ in base)[107] == 3,
         "first eligible quadratic field or its three-part changed")
    need(records["TERMINAL"] == [[107, len(candidates)]], "terminal marker differs")
    need(records["CANDIDATE"] == [[107, 3, [3], [[0]]]], "class transfer differs")
    need(records["THREE_TORSION"] == [[107, [1], [0]], [107, [2], [0]]],
         "three-torsion coverage differs")

    field_s, lower, upper, basis0, basis1 = records["FIELDS"][0]
    need(field_s == 107 and lower == ["-321", "0", "1"] and len(basis1) == 6,
         "field certificate differs")
    first_witness = records["WITNESS"][0]
    _, g = records["GENERATOR_TOWER"][0]
    need(first_witness[2] == [[2, 1], [0, 1]], "first ideal changed")
    need(list(map(str, norm_cubic(g))) == first_witness[-1], "generator's independent norm")
    norm_minus2_or_plus2 = [321*b*b+8*sign for b in range(4) for sign in (-1, 1)]
    need(215**2-321*12**2 == 1 and 17**2 < 321 < 18**2 and 2*(215+12*18) < 30**2,
         "quadratic unit reduction bound")
    need(all(x < 0 or isqrt(x)**2 != x for x in norm_minus2_or_plus2),
         "the norm equation could have a solution")
    _, epsilon, element, denominator, integral_basis_coordinates = records["FIELD_NORM_WITNESS"][0]
    need(list(map(str, norm_cubic(element))) == epsilon == ["215", "12"],
         "field-element independent norm differs")
    trace = 6*Fraction(element[0][0])+12*Fraction(element[2][0])
    need(trace.denominator > 1 and denominator > 1, "field norm witness integrality control")
    short_s, short, short_denom, short_int_basis = records["SHORT_FIELD_NORM_WITNESS"][0]
    need(short_s == 107 and list(map(str, norm_cubic(short))) == epsilon,
         "short witness independent norm differs")
    need(norm_cubic(((15, 1), (-3, 0), (0, 0))) == (17442, 969)
         and norm_cubic(((15, -1), (-3, 0), (0, 0))) == (17442, -969),
         "short witness numerator or denominator norm")
    short_trace = 6*Fraction(short[0][0])+12*Fraction(short[2][0])
    need(short_trace == Fraction(654, 323) and short_denom == 323,
         "short witness trace or integral-basis denominator differs")
    numerator = ((15, 1), (-3, 0), (0, 0))
    short_denominator = ((15, -1), (-3, 0), (0, 0))
    need(multiply_cubic(short, short_denominator) == numerator, "short fraction coordinates differ")
    return {
        "pari_version": records["PARI"][0][0],
        "quadratic_scan": {
            "strict_upper_bound": 108, "count": len(base),
            "below_first": sum(s < 107 for s in expected),
            "rows": [{"s": s, "h": h, "class_invariants": cyc, "discriminant": disc}
                     for s, h, cyc, disc in base],
            "eligible_three_class_candidates": candidates,
        },
        "first_prime": 107, "first_index": 3,
        "transfers_tested": records["CANDIDATE"],
        "tested_three_torsion": records["THREE_TORSION"],
        "fields": {"quadratic_polynomial": lower, "sextic_polynomial": upper,
                   "quadratic_integral_basis": basis0, "sextic_integral_basis": basis1},
        "principal_generators": [
            {"source_coordinates": x, "source_HNF": H, "extended_HNF": J,
             "generator_sextic_integral_basis": v, "relative_norm": w}
            for _, x, H, J, v, w in records["WITNESS"]],
        "first_generator_tower_basis": g,
        "independent_nonprincipal_norm_control": {
            "possible_a_squares_for_0_le_b_le_3": norm_minus2_or_plus2,
            "norm_equation_solutions": 0,
        },
        "field_element_norm_witness": {
            "target_in_quadratic_power_basis": epsilon,
            "element_in_tower_basis": element,
            "denominator_in_integral_basis": denominator,
            "integral_basis_coordinates": integral_basis_coordinates,
            "absolute_trace": str(trace), "absolute_trace_denominator": trace.denominator,
        },
        "short_field_element_norm_witness": {
            "expression": "(15-3*t+sqrt(321))/(15-3*t-sqrt(321))",
            "target_in_quadratic_power_basis": epsilon,
            "element_in_tower_basis": short,
            "denominator_in_integral_basis": short_denom,
            "integral_basis_coordinates": short_int_basis,
            "absolute_trace": str(short_trace), "absolute_trace_denominator": short_trace.denominator,
        },
    }

def multiply_cubic(left, right):
    direct = [(0, 0) for _ in range(5)]
    for i, a in enumerate(left):
        for j, b in enumerate(right):
            direct[i+j] = add(direct[i+j], mul(tuple(map(Fraction, a)), tuple(map(Fraction, b))))
    for i in (4, 3):
        direct[i-3] = add(direct[i-3], scale(-1, direct[i]))
        direct[i-2] = add(direct[i-2], scale(3, direct[i]))
    return tuple(direct[:3])
