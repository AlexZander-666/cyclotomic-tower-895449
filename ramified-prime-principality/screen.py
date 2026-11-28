#!/usr/bin/env python3
"""Independent cubic-ring, dyadic pairing, and principal-ideal controls."""

from argparse import ArgumentParser
from fractions import Fraction
from hashlib import sha256
from itertools import product
import json
from math import isqrt
from pathlib import Path

LIMIT = 50000
GENERATOR_BOUND = 60
ONE = (1, 0, 0)
MINUS_ONE = (-1, 0, 0)
T = (0, 1, 0)
B = (0, -1, 0)
GAMMA_T = (2, -1, -1)


def mul(x, y):
    a, b, c = x
    d, e, f = y
    c3 = b * f + c * e
    c4 = c * f
    return a * d - c3, a * e + b * d + 3 * c3 - c4, a * f + b * e + c * d + 3 * c4


def reduce_mod(vector, modulus):
    return tuple(entry % modulus for entry in vector)


def power_mod(value, exponent, modulus):
    result = ONE
    for _ in range(exponent):
        result = reduce_mod(mul(result, value), modulus)
    return result


def gamma(value):
    a, b, c = value
    return tuple(a * v + b * w + c * z
                 for v, w, z in zip(ONE, GAMMA_T, mul(GAMMA_T, GAMMA_T), strict=True))


def norm(a, b, c):
    # Matrix columns in (1,t,t^2) are (a,b,c), (-c,a+3c,b), (-b,3b-c,a+3c).
    diagonal = a + 3 * c
    corner = 3 * b - c
    return (a * (diagonal * diagonal - b * corner)
            + c * (b * diagonal - c * corner) - b * (b * b - c * diagonal))


def evaluate(vector, value, modulus):
    a, b, c = vector
    return (a + b * value + c * value * value) % modulus


def character(value, prime):
    result = pow(value, (prime - 1) // 2, prime)
    assert result in (1, prime - 1)
    return 1 if result == 1 else -1


def roots(prime):
    split = [x for x in range(prime) if (x**3 - 3*x + 1) % prime == 0]
    assert len(split) == 3
    start = split[0]
    second = evaluate(GAMMA_T, start, prime)
    third = evaluate(GAMMA_T, second, prime)
    assert sorted((start, second, third)) == split and evaluate(GAMMA_T, third, prime) == start
    return start, second, third


def trace(value):
    squares = [power_mod(value, i, 2) for i in (1, 2, 4)]
    total = tuple(sum(c) % 2 for c in zip(*squares))
    assert total[1:] == (0, 0)
    return total[0]


def dyadic_coordinate(value):
    seventh = power_mod(value, 7, 4)
    assert reduce_mod(seventh, 2) == ONE
    return tuple((u - v) // 2 for u, v in zip(seventh, ONE, strict=True))


def dyadic_controls():
    base = (ONE, T, (0, 0, 1))
    matrix = [[trace(mul(u, v)) for v in base] for u in base]
    assert matrix == [[1, 0, 0], [0, 0, 1], [0, 1, 0]]
    orbit = (B, gamma(B), gamma(gamma(B)))
    coordinates = [dyadic_coordinate(unit) for unit in orbit]
    assert coordinates == [(0, 0, 1), (0, 1, 0), (0, 1, 1)]
    assert all(trace(unit) == 0 for unit in coordinates)
    assert dyadic_coordinate(MINUS_ONE) == ONE
    elements = list(product((0, 1), repeat=3))
    norm_residue_pairs = 0
    for u in elements:
        attainable = set()
        for z in elements:
            term = mul(u, mul(z, z))
            attainable.add(tuple((a+b) % 2 for a, b in zip(z, term, strict=True)))
        for v in elements:
            passes = v in attainable
            assert passes == (trace(mul(u, v)) == 0)
            norm_residue_pairs += passes
    assert norm_residue_pairs == 36
    return {"trace_pairing_in_1_t_t2": matrix, "b_orbit_coordinates": coordinates,
            "minus_one_coordinate": ONE, "mod2_norm_form_pairs": 64,
            "mod2_norm_form_solvable_pairs": norm_residue_pairs}


def real_sign(vector, interval):
    """Refine one disjoint rational root bracket until the unit's sign is certified."""
    def polynomial(x):
        return x**3 - 3*x + 1

    lower, upper = map(Fraction, interval)
    assert polynomial(lower) * polynomial(upper) < 0
    a, b, c = vector
    while True:
        low_linear, high_linear = sorted((b + c * lower, b + c * upper))
        products = (lower * low_linear, lower * high_linear,
                    upper * low_linear, upper * high_linear)
        if a + min(products) > 0:
            return 1
        if a + max(products) < 0:
            return -1
        middle = (lower + upper) / 2
        if polynomial(lower) * polynomial(middle) < 0:
            upper = middle
        else:
            lower = middle


def signature(vector):
    return tuple(real_sign(vector, interval) for interval in ((-2, -1), (0, 1), (1, 2)))


def signed_unit_choices():
    choices = []
    for n, j, k in product((0, 1), repeat=3):
        unit = mul(B if j else ONE, gamma(B) if k else ONE)
        if n:
            unit = mul(MINUS_ONE, unit)
        choices.append(unit)
    assert len(set(map(signature, choices))) == 8
    return choices


def generators(prime_set):
    found = {}
    values = range(-GENERATOR_BOUND, GENERATOR_BOUND + 1)
    for candidate in product(values, repeat=3):
        absolute_norm = norm(*candidate)
        if absolute_norm in prime_set:
            size = max(map(abs, candidate)), sum(map(abs, candidate)), candidate
            if absolute_norm not in found or size < found[absolute_norm]:
                found[absolute_norm] = size
    assert found.keys() == prime_set, f"unrepresented split primes: {sorted(prime_set - found.keys())}"
    return {s: value for s, (_, _, value) in found.items()}


def field_data(s, position, generator, unit_choices):
    assert norm(*generator) == s
    assert mul(mul(generator, gamma(generator)), gamma(gamma(generator))) == (s, 0, 0)
    residues = [evaluate(generator, root, s) for root in position]
    assert residues.count(0) == 1
    target = residues.index(0)
    other = [i for i in range(3) if i != target]
    parity = tuple(character(residues[i], s) for i in other)
    sign3 = character(evaluate(generator, 2, 3), 3)
    assert sign3 == character(s % 3, 3)
    for unit in unit_choices:
        twisted = mul(generator, unit)
        unit_places = [character(evaluate(unit, position[i], s), s) for i in other]
        unit_places.append(character(evaluate(unit, 2, 3), 3))
        assert len(set(unit_places)) == 1
        signs = tuple(character(evaluate(twisted, position[i], s), s) for i in other)
        assert signs == tuple(a*b for a, b in zip(parity, unit_places[:2], strict=True))

    positive = next(mul(generator, unit) for unit in unit_choices
                    if signature(mul(generator, unit)) == (1, 1, 1))
    assert norm(*positive) == s and dyadic_coordinate(positive) == ONE
    assert dyadic_coordinate(gamma(positive)) == ONE
    assert parity[0] * parity[1] == (-1)**trace(ONE) == -1

    return {"generator_positive_rational_norm": generator, "rational_norm": s,
            "target_root": position[target], "residues": residues,
            "other_root_characters": parity, "character_at_3": sign3,
            "totally_positive_generator": positive,
            "totally_positive_dyadic_coordinate": dyadic_coordinate(positive),
            "unit_square_classes_checked": len(unit_choices),
            "two_sign_pass": parity[0] == parity[1],
            "three_sign_pass": parity[0] == parity[1] == sign3}


def prime_rows():
    eligible = [p for p in range(7, LIMIT + 1, 4) if p % 9 in (1, 8)
                and all(p % d for d in range(2, isqrt(p) + 1))]
    rows = [{"s": s, "roots_in_gamma_order": roots(s)} for s in eligible]
    for row in rows:
        s = row["s"]
        row["b_characters_in_gamma_order"] = [character(-r % s, s)
                                               for r in row["roots_in_gamma_order"]]
        assert sum(value == -1 for value in row["b_characters_in_gamma_order"]) in (0, 2)
    selected = {row["s"] for row in rows if all(value == 1 for value in row["b_characters_in_gamma_order"])}
    all_generators = generators(selected)
    units = signed_unit_choices()
    for row in rows:
        s = row["s"]
        if s not in selected:
            continue
        position = row["roots_in_gamma_order"]
        generator = all_generators[s]
        while evaluate(generator, position[0], s):
            generator = gamma(generator)
        row["prescreen"] = field_data(s, position, generator, units)
    return rows


def class_group_controls():
    groups = []
    for modulus in (2, 4, 8):
        def rotation(point):
            x, y = point
            return -y % modulus, (x - y) % modulus

        generator = modulus // 2, 0
        orbit = [generator, rotation(generator), rotation(rotation(generator))]
        assert len(set(orbit)) == 3 and rotation(orbit[-1]) == generator
        assert all(sum(c) % modulus == 0 for c in zip(*orbit, strict=True))
        squares = {(2*a % modulus, 2*b % modulus) for a, b in product(range(modulus), repeat=2)}
        assert (generator in squares) == (modulus >= 4) and generator != (0, 0)
        groups.append({"group_invariant_factors": [modulus, modulus],
                       "three_nonprincipal_order_two_classes": orbit,
                       "square_class_condition": generator in squares})
    return groups


def ideal_controls():
    # w=(1+sqrt(57))/2 is integral and has trace 1 and norm -14.
    a = (-7, -5, -4)
    b = (-2, -2, -1)
    squared_a, cross, squared_b = mul(a, a), mul(a, b), mul(b, b)
    alpha_norm = tuple(x+y-14*z for x, y, z in zip(squared_a, cross, squared_b, strict=True))
    assert alpha_norm == (10, -33, 12) and norm(*alpha_norm) == 19
    position = roots(19)
    assert [r for r in position if evaluate(alpha_norm, r, 19) == 0] == [3]
    assert (evaluate(a, 3, 19) + 10 * evaluate(b, 3, 19)) % 19 == 0
    p = (2, 0, -3)
    assert norm(*p) == 71
    off_diagonal = {str(r): (evaluate(p, r, 71), character(evaluate(p, r, 71), 71))
                    for r in roots(71) if r != 41}
    assert off_diagonal == {"46": (44, -1), "55": (15, 1)}
    assert evaluate(p, 41, 71) == 0 and all(character(-t % 71, 71) == 1 for t in roots(71))

    # Without the base-unit character hypothesis, even the weaker comparison can depend on the generator.
    q19 = (2, -1, -2)
    assert norm(*q19) == 19 and evaluate(q19, 3, 19) == 0
    equality = []
    for q in (q19, mul(q19, gamma(B))):
        signs = tuple(character(evaluate(q, r, 19), 19) for r in (9, 7))
        equality.append(signs[0] == signs[1])
    assert equality == [False, True]
    return {
        "principal_control_s19": {"coefficients_A": a, "coefficients_B": b,
                                   "field_element": "A+B*(1+sqrt(57))/2",
                                   "relative_norm": alpha_norm, "absolute_norm": 19,
                                   "base_root_of_unique_prime": 3,
                                   "unit_hypothesis": False},
        "nonprincipal_certificate_s71": {"base_generator": p, "absolute_base_norm": 71,
                                         "base_root": 41, "off_diagonal_residues_and_signs": off_diagonal,
                                         "class_exact_order": 2,
                                         "principal_square_generated_by_base_generator": True},
        "generator_dependence_without_hypothesis_s19": {
            "generator": q19, "unit_multiplier": gamma(B),
            "equality_before_and_after": equality},
    }


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    rows = prime_rows()
    cases = [row for row in rows if "prescreen" in row]
    assert not any(row["prescreen"]["two_sign_pass"] for row in cases)
    record = {"status": "RAMIFIED_PRIME_EXACT_SIGN_SCREEN_CHECKED", "exit_code": 0,
              "source_sha256": sha256(Path(__file__).read_bytes()).hexdigest(),
              "prime_limit": LIMIT, "eligible_count": len(rows),
              "all_b_square_count": len(cases), "two_sign_survivors": [], "three_sign_survivors": [],
              "dyadic": dyadic_controls(), "ideal_controls": ideal_controls(),
              "abstract_square_vs_principal_controls": class_group_controls(),
              "rows": rows}
    with args.output.open("x") as output:
        json.dump(record, output, indent=2, sort_keys=True)
        output.write("\n")
    print(record["status"], len(rows), len(cases))


if __name__ == "__main__":
    main()
