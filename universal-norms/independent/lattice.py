"""Exact integer lattice constraints and Smith invariants via determinantal divisors."""

from itertools import combinations, permutations
from math import gcd, prod

from field import add, require, scale, solve


def bezout(a, b):
    old, rem = a, b
    r, s, u, v = 1, 0, 0, 1
    while rem:
        quotient = old // rem
        old, rem = rem, old - quotient * rem
        r, u = u, r - quotient * u
        s, v = v, s - quotient * v
    return (old, r, s) if old > 0 else (-old, -r, -s)


def isolate_row(columns, row):
    """By unimodular column operations leave one generator with the entire row gcd."""
    values = [sum(a*b for a, b in zip(row, vector, strict=True)) for vector in columns]
    index = next((i for i, value in enumerate(values) if value), None)
    if index is None:
        return None
    work = columns.copy()
    work[0], work[index] = work[index], work[0]
    values[0], values[index] = values[index], values[0]
    pivot = values[0]
    for j in range(1, len(work)):
        value = values[j]
        if value:
            divisor, c, d = bezout(pivot, value)
            x, y = work[0], work[j]
            work[0] = add(scale(x,c), scale(y,d))
            work[j] = add(scale(x,-value//divisor), scale(y,pivot//divisor))
            pivot = divisor
    return work if pivot > 0 else [scale(work[0], -1), *work[1:]]


def identity(n):
    return [tuple(int(i == j) for i in range(n)) for j in range(n)]


def kernel(rows, dimension):
    basis = identity(dimension)
    for row in rows:
        isolated = isolate_row(basis,row)
        if isolated is not None:
            basis = isolated[1:]
    return basis


def span(columns, rank):
    """Integral basis of a full-rank column lattice, using successive row gcds."""
    basis = []
    for i, row in enumerate(identity(rank)):
        isolated = isolate_row(columns,row)
        require(isolated is not None, f"rank drops at coordinate {i}")
        basis.append(isolated[0])
        columns = isolated[1:]
    require(not any(any(value) for value in columns), "uneliminated lattice columns")
    return basis


def integer_coordinates(basis, value):
    coordinates = solve(basis,value)
    require(all(coef.denominator == 1 for coef in coordinates),
            "the element is outside the requested integer lattice")
    return tuple(int(coef) for coef in coordinates)


def det(columns, indices):
    rows = [[column[index] for column in columns] for index in indices]
    n = len(indices)
    return sum((-1)**sum(p[i]>p[j] for i in range(n) for j in range(i+1,n))
               * prod(rows[i][p[i]] for i in range(n)) for p in permutations(range(n)))


def smith(generators, rank):
    divisors = [1]
    for size in range(1,rank+1):
        minors = (det(columns, rows) for rows in combinations(range(rank),size)
                  for columns in combinations(generators,size))
        divisors.append(gcd(*minors))
    require(all(b and b%a==0 for a,b in zip(divisors,divisors[1:])), "singular or invalid Smith data")
    factors = [b//a for a,b in zip(divisors,divisors[1:])]
    require(all(b%a==0 for a,b in zip(factors,factors[1:])), "invariant factors not divisible")
    return factors, divisors


def norm_one_lattice(tau_columns, signs):
    rank = len(tau_columns)
    equations = [tuple(value+int(i==j) for j,value in enumerate(row)) + (0,)
                 for i,row in enumerate(zip(*tau_columns))]
    equations.append(tuple(signs) + (-2,))
    lifted = kernel(equations,rank+1)
    basis = [column[:-1] for column in lifted]
    require(all(all(sum(a*b for a,b in zip(row,column)) == 0 for row in equations)
                for column in lifted), "norm equations or their parity failed")
    return basis, lifted


def quotients(lower, unit_columns):
    rank = len(lower)
    included = [integer_coordinates(lower,element) for element in unit_columns]
    factors, minors = smith(included,rank)
    # In L/D the image of multiplication by its 3-primary order is precisely
    # the prime-to-3 part. Thus this lattice is the full prime-to-3 saturation.
    power = 1
    while minors[-1] % (3*power) == 0:
        power *= 3
    saturated = span(included + [scale(vector,power) for vector in identity(rank)],rank)
    l_over_v, l_over_v_minors = smith(saturated,rank)
    v_over_d, v_over_d_minors = smith([integer_coordinates(saturated,column) for column in included],rank)
    require(prod(l_over_v)==power and prod(v_over_d)*power==minors[-1] and gcd(prod(v_over_d),3)==1,
            "prime-to-3 saturation has wrong index")
    actual = [tuple(sum(c*vector[i] for c,vector in zip(column,lower)) for i in range(len(lower[0])))
              for column in saturated]
    return {"l_mod_d_smith":factors,"l_mod_v_smith":l_over_v,"v_mod_d_smith":v_over_d,
            "indices":[minors[-1], power,prod(v_over_d)],
            "d_in_l_columns":included,"v_in_l_columns":saturated,"v_free_columns":actual,
            "determinantal_divisors":{"L/D":minors,"L/V":l_over_v_minors,"V/D":v_over_d_minors},
            "saturation_multiple":power}
