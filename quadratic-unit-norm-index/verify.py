#!/usr/bin/env python3
"""Check the pure real cyclotomic class-number witnesses with Python integers."""

import argparse
from fractions import Fraction
from hashlib import sha256
import json
from math import comb, factorial, isqrt
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from groups import twist_trace_controls


def require(condition, message):
    if not condition:
        raise ValueError(message)


def prime(p):
    return p >= 2 and all(p % d for d in range(2, isqrt(p) + 1))


def chebyshev_layer(k):
    """C_{3^k}(T)+1, where C_s(x+x^-1)=x^s+x^-s."""
    previous, current = [2], [0, 1]
    for _ in range(1, 3**k):
        shifted = [0, *current]
        for index, coefficient in enumerate(previous):
            shifted[index] -= coefficient
        previous, current = current, shifted
    current[0] += 1
    return current


def shift_at_two(polynomial):
    return [(-1)**i * sum(polynomial[j] * comb(j, i) * 2**(j-i)
                           for j in range(i, len(polynomial)))
            for i in range(len(polynomial))]


def reduce_polynomial(vector, modulus):
    degree = len(modulus) - 1
    out = list(vector) + [0] * max(0, degree - len(vector))
    for i in range(len(out) - 1, degree - 1, -1):
        lead = out.pop()
        for j in range(degree):
            out[i-degree+j] -= lead * modulus[j]
    return out


def determinant(rows):
    """Fraction-free Bareiss determinant."""
    matrix = [list(row) for row in rows]
    sign, former_pivot = 1, 1
    for k in range(len(matrix) - 1):
        pivot_index = next((i for i in range(k, len(matrix)) if matrix[i][k]), None)
        if pivot_index is None:
            return 0
        if pivot_index != k:
            matrix[k], matrix[pivot_index] = matrix[pivot_index], matrix[k]
            sign = -sign
        pivot = matrix[k][k]
        for i in range(k+1, len(matrix)):
            for j in range(k+1, len(matrix)):
                product = matrix[i][j]*pivot - matrix[i][k]*matrix[k][j]
                matrix[i][j], remainder = divmod(product, former_pivot)
                require(not remainder, "Bareiss division is not exact")
            matrix[i][k] = 0
        former_pivot = pivot
    return sign * matrix[-1][-1]


def norm(polynomial, coordinates):
    degree = len(polynomial) - 1
    columns = [reduce_polynomial([0]*i + list(coordinates), polynomial) for i in range(degree)]
    return determinant(list(zip(*columns)))


def residue_degree(p, k):
    conductor = 3**(k+1)
    for exponent in range(k+1):
        degree = 3**exponent
        if pow(p, degree, conductor) in (1, conductor-1):
            return degree
    raise ValueError("no Frobenius order modulo sign")


def minkowski(k, witnesses):
    degree = 3**k
    polynomial = chebyshev_layer(k)
    # The shift is Eisenstein and hence the displayed primitive polynomial
    # is irreducible, with a unique totally ramified prime above 3.
    shifted = shift_at_two(polynomial)
    require(shifted[0] == 3 and abs(shifted[-1]) == 1 and not any(a % 3 for a in shifted[:-1]),
            "the shift is not Eisenstein at 3")
    derivative = [i * a for i, a in enumerate(polynomial) if i]
    discriminant_bound = abs(norm(polynomial, derivative))
    sq = isqrt(discriminant_bound)
    require(sq**2 == discriminant_bound and discriminant_bound == [1, 81, 3**22][k],
            "unexpected power-polynomial discriminant")
    # A power-basis discriminant bounds the field discriminant from above.
    upper = Fraction(factorial(degree)*sq, degree**degree)
    bound = upper.numerator // upper.denominator
    candidates = []
    for p in range(2, bound+1):
        if not prime(p):
            continue
        f = 1 if p == 3 else residue_degree(p, k)
        if p**f <= bound:
            candidates.append((p, f))

    covered = []
    for p, f in candidates:
        require(p == 3 or f == 1, "a witness does not cover all prime ideals by conjugation")
        coordinates = witnesses[str(p)]
        value = norm(polynomial, coordinates)
        require(abs(value) == p**f, f"wrong principal prime ideal norm at {p}")
        covered.append({"p":p,"residue_degree":f,"norm":value,"coordinates_low_first":coordinates})
    require(candidates == ([(3,1),(53,1),(107,1),(109,1),(163,1)] if k == 2 else []),
            "unexpected list of small prime ideals")
    require(norm(polynomial,witnesses["3"]) == 3, "missing principal generator for the prime above 3")
    return {"k":k,"degree":degree,"polynomial_low_first":polynomial,"power_discriminant":discriminant_bound,
            "minkowski_bound":str(upper),"small_prime_norm_witnesses":covered,"class_number":1}


def verify(path):
    raw = path.read_bytes()
    data = json.loads(raw)
    require(data["schema"] == "quadratic-unit-index-witness/v1", "unrecognized witness schema")
    q = data["prime_q"]
    require(q == 298483 and prime(q) and q%9 == 7 and q%4 == 3 and (3*q)%4 == 1,
            "incorrect prime, quadratic discriminant, or ramification input")
    h_classes = [minkowski(k,data["principal_norm_witnesses_low_first"]) for k in range(3)]
    finite = []
    for k in range(4):
        degree = 3**k
        require(residue_degree(q,k) == degree, "q has wrong decomposition in a real cyclotomic layer")
        finite.append({"k":k,"degree":degree,"e_3":degree,"f_q":degree,
                       "quadratic_unit_norm_index_when_H_class_number_is_odd":2,
                       "elementary_two_quotient_rank_when_H_class_number_is_odd":degree-1,
                       "two_quotient_order_when_H_class_number_is_odd":2**(degree-1)})
    require([row["two_quotient_order_when_H_class_number_is_odd"] for row in finite] ==
            [1,4,256,67108864], "the finite index table is wrong")
    factors = twist_trace_controls()
    return {"schema":"quadratic-unit-index-portable/v1","status":"QUADRATIC_UNIT_INDEX_PORTABLE_CHECKED",
            "exit_code":0,"witness_sha256":sha256(raw).hexdigest(),"f":3*q,
            "pure_real_class_numbers_certified_by_minkowski":h_classes,
            "index_examples":finite,"transition_augmentation_model":factors,
            "scope":{"actual_full_unit_computation":"none in this portable verifier",
                     "class_number_layers_computed":[0,1,2],
                     "transition_validation":"abstract augmentation model through n=5",
                     "general_norm_index_inputs":"odd class number of H and the strongly ambiguous ideal-class formula"}}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--witness",type=Path,default=HERE/"witness.json")
    args = parser.parse_args()
    print(json.dumps(verify(args.witness),indent=2,sort_keys=True))
