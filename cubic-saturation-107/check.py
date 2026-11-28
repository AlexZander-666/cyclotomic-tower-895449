"""Verify the 107 cubic-saturation certificate using Python's standard library."""

from fractions import Fraction
from hashlib import sha256
from itertools import combinations, permutations
from math import isqrt, prod
import json
from pathlib import Path


M, D = 963, 321
ONE = (1, 0, 0, 0, 0, 0)
PHASES = (1, 4, 16)


def check(condition, message):
    if not condition:
        raise ArithmeticError(message)


def character(a, p):
    value = pow(a % p, (p - 1) // 2, p)
    return -1 if value == p - 1 else value


KERNEL = tuple(a for a in range(1, M) if a % 9 in (1, 8)
               and character(a, 3) * character(a, 107) == 1)
TAU = next(a for a in range(1, M, 9) if character(a, 107) == -1)


def field_mul(a, b):
    coeff = [[0] * 5 for _ in range(2)]
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            r, t = i // 3 + j // 3, i % 3 + j % 3
            coeff[r % 2][t] += x * y * (D if r == 2 else 1)
    for c in coeff:
        for k in (4, 3):
            c[k - 3] -= c[k]
            c[k - 2] += 3 * c[k]
    return tuple(coeff[0][:3] + coeff[1][:3])


def cyclic_mul(a, b):
    coeff = [0] * M
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                if y:
                    coeff[(i + j) % M] += x * y
    return coeff


def put_terms(terms):
    coeff = [0] * M
    for k, c in terms:
        coeff[k % M] += c
    return coeff


def phi_963():
    # Phi_963(X) = (X^642 + X^321 + 1) / (X^6 + X^3 + 1).
    dividend = put_terms(((642, 1), (321, 1), (0, 1)))
    quotient = [0] * 637
    for k in range(642, 5, -1):
        quotient[k - 6] = c = dividend[k]
        for j in (k, k - 3, k - 6):
            dividend[j] -= c
    check(not any(dividend) and sum(quotient) == 1, "cyclotomic quotient")
    return quotient


def exact_norm_orbits(units, epsilon):
    phi = phi_963()
    degree = len(phi) - 1
    support = [(i, c) for i, c in enumerate(phi[:-1]) if c]

    def reduce(poly):
        poly = list(poly)
        for k in range(M - 1, degree - 1, -1):
            if poly[k]:
                for j, c in support:
                    poly[k - degree + j] -= poly[k] * c
        return tuple(poly[:degree])

    t = put_terms(((107, 1), (-107, 1)))
    r = put_terms((9 * a + sign * 321, sign * character(a, 107))
                  for a in range(1, 107) for sign in (1, -1))
    squared_r = cyclic_mul(r, r)
    squared_r[0] -= D
    check(not any(reduce(squared_r)), "Gauss product square")
    t2 = cyclic_mul(t, t)
    basis = (put_terms(((0, 1),)), t, t2, r, cyclic_mul(r, t), cyclic_mul(r, t2))

    def verify(element, expected):
        # All exported coordinates are halves. Clear that denominator before reduction.
        numerators = [2 * x for x in element]
        check(all(x.denominator == 1 for x in numerators), "unexpected coordinate denominator")
        zero = [sum(int(a) * b for a, b in zip(numerators, col, strict=True)) - 2*c
                for col, c in zip(zip(*basis, strict=True), expected, strict=True)]
        check(not any(reduce(zero)), "exact cyclotomic-to-field embedding")

    eta_orbit = [put_terms((107 * a * e, 1) for e in (4, 5)) for a in PHASES]
    for element, eta in zip(units[:2], eta_orbit[:2], strict=True):
        verify(element, eta)
    eta_norm = cyclic_mul(cyclic_mul(eta_orbit[0], eta_orbit[1]), eta_orbit[2])
    eta_norm[0] += 1
    check(not any(reduce(eta_norm)), "vertical norm of eta")
    check(len(KERNEL) == 106, "Galois kernel size")
    for a, element in zip(PHASES, units[2:], strict=True):
        beta = put_terms(((0, 1),))
        for h in KERNEL:
            k = a * h % M
            beta = [c - beta[i - k] for i, c in enumerate(beta)]
        verify(element, beta)
    beta_norm = field_mul(field_mul(units[2], units[3]), units[4])
    epsilon_cubed = field_mul(field_mul(epsilon, epsilon), epsilon)
    check(epsilon == (215, 0, 0, 12, 0, 0) and 215**2 - D * 12**2 == 1,
          "oriented integral quadratic unit")
    check(beta_norm == epsilon_cubed, "global vertical norm of beta")
    check(len({a * h % M for a in PHASES + tuple(TAU * j for j in PHASES)
               for h in KERNEL}) == 636, "six Galois cosets")
    return [str(c) for c in beta_norm]


def residue_rows(p, units, epsilon):
    check(p > 1 and (p - 1) % M == 0 and all(p % q for q in range(2, isqrt(p) + 1)),
          "prime must split completely in the ambient field")
    z = next(root for a in range(2, p)
             if (root := pow(a, (p - 1) // M, p)) != 1
             and pow(root, M // 3, p) != 1 and pow(root, M // 107, p) != 1)
    check(pow(z, M, p) == 1, "cyclotomic root order")
    mu = pow(z, M // 3, p)
    logarithms = {pow(mu, j, p): j for j in range(3)}
    check(len(logarithms) == 3, "cubic character orientation")
    rows = []
    for a in PHASES + tuple(TAU * j for j in PHASES):
        x = pow(z, a, p)
        t = (pow(x, 107, p) + pow(x, -107, p)) % p
        r = ((pow(x, 321, p) - pow(x, -321, p)) *
             sum(character(j, 107) * pow(x, 9*j, p) for j in range(1, 107))) % p
        check((t**3 - 3*t + 1) % p == 0 and (r*r - D) % p == 0,
              "independent local field relations")
        values = [(pow(x, 428*j, p) + pow(x, 535*j, p)) % p for j in PHASES[:2]]
        values += [prod((1 - pow(x, h*j, p)) % p for h in KERNEL) % p for j in PHASES]
        unit = (215 + 12*r) % p
        basis = (1, t, t*t, r, r*t, r*t*t)
        check(values + [unit] == [sum(x.numerator * pow(x.denominator, -1, p) * b
                                              for x,b in zip(element, basis, strict=True)) % p
                                   for element in [*units, epsilon]], "residue orientation")
        check(all(values) and prod(values[2:]) % p == pow(unit, 3, p), "residue cube identity")
        logs = [logarithms[pow(v, (p - 1) // 3, p)] for v in values[:4] + [unit]]
        rows.append({"exponent": a % M, "t": t, "r": r, "unit_values": values[:4] + [unit],
                     "cubic_logs": logs})
    check(len({(row['t'], row['r']) for row in rows}) == 6 and
          len({row['r'] for row in rows[:3]}) == len({row['r'] for row in rows[3:]}) == 1 and
          (rows[0]['r'] + rows[3]['r']) % p == 0, "six distinct reductions in two vertical blocks")
    return {"prime": p, "z": z, "mu": mu, "rows": rows}


def det(matrix):
    d = len(matrix)
    return sum((-1)**sum(order[i] > order[j] for i in range(d) for j in range(i+1, d)) *
               prod(matrix[i][order[i]] for i in range(d))
               for order in permutations(range(d))) % 3


def main():
    data_path = Path(__file__).resolve().with_name('data.json')
    data = json.loads(data_path.read_bytes())
    units = [tuple(map(Fraction, vs)) for vs in data['units']]
    epsilon = tuple(map(Fraction, data['epsilon']))
    norm = exact_norm_orbits(units, epsilon)
    cases = [residue_rows(p, units, epsilon) for p in data['primes']]
    check(len({case['prime'] for case in cases}) == 2, "two distinct rational primes")
    rows = []
    for case in cases:
        matrix = [row['cubic_logs'] for row in case['rows']]
        case['triple_sums_mod3'] = [[sum(col) % 3 for col in zip(*matrix[s:s+3], strict=True)]
                                    for s in (0, 3)]
        case['five_row_dets_mod3'] = [det(block) for block in combinations(matrix, 5)]
        check(case['triple_sums_mod3'] == [[0] * 5] * 2 and not any(case['five_row_dets_mod3']),
              "one-prime rank obstruction")
        # The 2x3 block relations allow candidate minors to use only the first two rows of each block.
        rows.extend((case['prime'], j, matrix[j]) for j in (0, 1, 3, 4))
    four = rows[:4]
    check(any(det([[row[2][j] for j in cols] for row in four])
              for cols in combinations(range(5), 4)), "first prime must reach rank four")
    five = next(four + [row] for row in rows[4:] if det([r[2] for r in four + [row]]))
    matrix = [row[2] for row in five]
    print(json.dumps({"status": "TWO_PRIME_FIVE_ROW_CUBIC_CERTIFICATE", "exit_code": 0,
                      "data_sha256": sha256(data_path.read_bytes()).hexdigest(),
                      "source_sha256": sha256(Path(__file__).read_bytes()).hexdigest(),
                      "beta_vertical_norm": norm, "cases": cases,
                      "selected_rows": [[p, i] for p, i, _ in five], "matrix": matrix,
                      "det_mod3": det(matrix), "minimal_rational_prime_count": 2}, indent=2))


if __name__ == '__main__':
    main()
