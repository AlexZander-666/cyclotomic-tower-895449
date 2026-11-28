#!/usr/bin/env python3
"""Replay the elementary Minkowski and principal-ideal certificates exactly."""
from argparse import ArgumentParser
from fractions import Fraction
from itertools import permutations
import json
from math import isqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent
ZERO, ONE = (0, 0), (1, 0)


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def prime(n):
    return n >= 2 and all(n % divisor for divisor in range(2, isqrt(n)+1))


def roots(p, d):
    return [w for w in range(p) if (w*w-w+(1-d)//4) % p == 0]


def quadratic_norm(u, v, d):
    require((u-v) % 2 == 0, 'nonintegral quadratic coordinates')
    n, rem = divmod(u*u-d*v*v, 4)
    require(rem == 0, 'nonintegral quadratic norm')
    return n


def check_prefix(rows):
    targets = [s for s in range(7, 107, 4) if prime(s)]
    require([row['s'] for row in rows] == targets, 'incomplete prime prefix')
    norms = []
    for row in rows:
        s, bound, generators = row['s'], row['bound'], row['generators']
        d = 3*s
        require(bound == isqrt(d)//2, f'wrong Minkowski bound for {s}')
        relevant = [p for p in range(2, bound+1) if prime(p) and roots(p, d)]
        require([p for p, _, _ in generators] == relevant, f'missing noninert prime at {s}')
        actual = [quadratic_norm(u, v, d) for p, u, v in generators]
        require(list(map(abs, actual)) == relevant, f'incorrect norm at {s}')
        norms.append([s, bound, relevant, actual])
    require(sum(len(row[2]) for row in norms) == 24, 'wrong number of norm generators')
    return norms


def add(z, w):
    return (z[0]+w[0], z[1]+w[1])


def scale(a, z):
    return (a*z[0], a*z[1])


def product(z, w, d):
    return (z[0]*w[0]+d*z[1]*w[1], z[0]*w[1]+z[1]*w[0])


def reduce(poly, modulus):
    for power in range(len(poly)-1, 2, -1):
        for j, coeff in enumerate(modulus[:3]):
            poly[power-3+j] = add(poly[power-3+j], scale(-coeff, poly[power]))
    return poly[:3]


def polynomial_mul(f, g, d):
    result = [ZERO]*(len(f)+len(g)-1)
    for i, z in enumerate(f):
        for j, w in enumerate(g):
            result[i+j] = add(result[i+j], product(z, w, d))
    return result


def characteristic(coordinates, cubic, d):
    columns = [reduce([ZERO]*j + coordinates, cubic) for j in range(3)]
    output = [ZERO]*4
    for permutation in permutations(range(3)):
        inversions = sum(a>b for i, a in enumerate(permutation) for b in permutation[i+1:])
        term = [ONE]
        for j, i in enumerate(permutation):
            term = polynomial_mul(term, [scale(-1, columns[j][i]), ONE if i == j else ZERO], d)
        for k, val in enumerate(term):
            output[k] = add(output[k], scale((-1)**inversions, val))
    return output


def in_integral_basis(value):
    a, b = value
    return (a-b, 2*b)


def norm_two_exclusions(d, epsilon):
    require(product(epsilon, (epsilon[0], -epsilon[1]), d) == ONE, 'base unit norm differs')
    # (sqrt(2 epsilon)+sqrt(2/epsilon))^2 = 2 Tr(epsilon)+4.
    require(4*epsilon[0]+4 == 864 < 4*d, 'Pell reduction bound differs')
    values = [d*v*v+8*sign for v in (0, 1) for sign in (-1, 1)]
    require(all(n < 0 or isqrt(n)**2 != n for n in values), 'a norm-two candidate is a square')
    return values


def check_107(data):
    d = data['discriminant']
    require(data['s'] == 107 and prime(107) and d == 321, 'wrong quadratic field')
    mod = data['cubic_polynomial_low_first']
    require(mod == [1, -3, 0, 1], 'wrong cubic field')
    require(all(t**3-3*t+1 != 0 for t in (-1, 1)), 'reducible cubic')
    require(-4*(-3)**3-27 == 81 and all((t**3-3*t+1) % 2 for t in (0, 1)), 'cubic mod-two test')
    require(roots(2, d) == [0, 1], 'wrong prime decomposition over two')
    coeff = [tuple(map(Fraction, row)) for row in data['alpha_in_1_t_t2_with_sqrt321_pairs']]
    char = characteristic(coeff, mod, d)
    expected = [tuple(map(Fraction, row)) for row in data['relative_characteristic_polynomial_low_first']]
    require(char == expected and char[-1] == ONE, 'relative characteristic polynomial differs')
    integral = [in_integral_basis(row) for row in char]
    require(all(Fraction(c).denominator == 1 for row in integral for c in row), 'alpha is not integral')
    norm = scale(-1, char[0])
    n = product(norm, (norm[0], -norm[1]), d)[0]
    require(n == data['absolute_norm'] == -8, 'incorrect signed absolute norm')
    a, b = in_integral_basis(norm)
    orientation = [int(a+j*b) % 2 for j in roots(2, d)]
    require(orientation == data['norm_orientation_at_w_roots'] == [0, 1], 'wrong orientation over two')
    half = characteristic([scale(Fraction(1, 2), v) for v in coeff], mod, d)
    require(any(Fraction(x).denominator != 1 for value in half for x in in_integral_basis(value)),
            'the alpha/2 negative integrality control failed')

    epsilon = tuple(data['base_unit_in_1_sqrt321'])
    require(epsilon == (215, 12), 'wrong base unit')
    pell = norm_two_exclusions(d, epsilon)
    target = 2*epsilon[0]
    bracket = [t**3-3*t for t in (7, 8)]
    require(bracket[0] < target < bracket[1], 'wrong unit cube trace bracket')
    # f(b+1)-f(b) = 3b^2+3b-2 for f(b)=b^3-3b. Away from
    # b=-1,0 this is positive, and f(-1), f(0), f(1) are all small.
    require(max(b**3-3*b for b in (-1, 0, 1)) < target, 'small trace control')

    decomposition = {p: roots(p, d) for p in (2, 3, 5, 7)}
    require(decomposition == {2:[0,1],3:[2],5:[0,1],7:[]}, 'wrong splitting pattern')
    base = data['base_norm_generators']
    require([quadratic_norm(u,v,d) for u,v,_ in base] == [n for _,_,n in base] == [3,10,-8],
            'wrong discriminant-321 generators')
    residues = [{p:[((u-v)//2+v*w) % p for w in rr] for p,rr in decomposition.items() if n%p == 0}
                for u,v,n in base]
    require(residues == [{3:[0]}, {2:[1,0],5:[4,0]}, {2:[0,1]}], 'wrong base generator residues')
    require(all((u*u+4) % 3 != 0 for u in range(3)), 'a norm-minus-one residue survived')
    require(all(isqrt(d*v*v+4)**2 != d*v*v+4 for v in range(1,24)), 'smaller positive unit')

    short_plus = scale(-1, characteristic([(15,1),(-3,0),ZERO], mod, d)[0])
    short_minus = scale(-1, characteristic([(15,-1),(-3,0),ZERO], mod, d)[0])
    require(short_plus == (17442, 969) and short_minus == (17442,-969)
            and product(epsilon, short_minus, d) == short_plus, 'short field norm differs')
    return {
        'source_prime_ideal': '(2,w), w=(1+sqrt(321))/2',
        'relative_characteristic_polynomial_low_first': [[str(x) for x in value] for value in char],
        'relative_norm': list(map(str,norm)), 'absolute_norm': int(n),
        'relative_norm_residues_at_two': orientation, 'quadratic_class_number': 3,
        'pell_exclusions': pell, 'cube_trace_bracket': bracket,
        'full_first_cubic_unit_norm_index': 3, 'alpha_over_2_negative_control': True,
    }


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    dataset = json.loads((HERE/'certificate.json').read_bytes())
    prefix = check_prefix(dataset['prime_prefix'])
    summary = {'status':'ELEMENTARY_FIRST_NORM_DEFECT_CERTIFICATE_VERIFIED', 'exit_code':0,
               'earlier_class_number_one_primes': [r[0] for r in prefix],
               'checked_minkowski_norm_pairs':24, 'minkowski_rows':prefix,
               'first_obstruction_prime':107, 'case_107':check_107(dataset['s107'])}
    with args.output.open('x') as handle:
        json.dump(summary,handle,indent=2)
        handle.write('\n')
    print(summary['status'])


if __name__ == '__main__':
    main()
