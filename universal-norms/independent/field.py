"""Small exact rational quotient rings and embeddings for layers zero and one."""

from fractions import Fraction


def require(test, explanation):
    if not test:
        raise ValueError(explanation)


def solve(columns, values):
    """Return the unique solution of a consistent full-column-rank rational system."""
    rows = [list(map(Fraction, row)) for row in zip(*columns, values, strict=True)]
    dimension = len(columns)
    for k in range(dimension):
        chosen = next((i for i in range(k, len(rows)) if rows[i][k]), None)
        require(chosen is not None, "algebraic basis is dependent")
        rows[k], rows[chosen] = rows[chosen], rows[k]
        leading = rows[k][k]
        rows[k] = [value / leading for value in rows[k]]
        for i, row in enumerate(rows):
            if i != k and row[k]:
                rows[i] = [a - row[k] * b for a, b in zip(row, rows[k])]
    require(all(not row[-1] for row in rows[dimension:]), "value is outside the specified basis")
    return tuple(row[-1] for row in rows[:dimension])


def add(left, right):
    return tuple(a + b for a, b in zip(left, right, strict=True))


def scale(value, scalar):
    return tuple(x * scalar for x in value)


class PolynomialRing:
    def __init__(self, polynomial):
        self.order = len(polynomial) - 1
        self.relation = tuple(Fraction(coef) for coef in polynomial[:-1])
        require(Fraction(polynomial[-1]) == 1, "defining polynomial is not monic")
        self.one = (1,) + (0,) * (self.order - 1)
        self.basis = tuple(tuple(int(i == j) for i in range(self.order)) for j in range(self.order))

    def reduce(self, value):
        a = list(value) + [0] * max(0, self.order - len(value))
        for i in range(len(a) - 1, self.order - 1, -1):
            if a[i]:
                for j, coef in enumerate(self.relation):
                    a[i - self.order + j] -= a[i] * coef
        return tuple(a[:self.order])

    def mul(self, left, right):
        x = [0] * (2 * self.order - 1)
        for i, a in enumerate(left):
            for j, b in enumerate(right):
                x[i + j] += a * b
        return self.reduce(x)


class RealTowerRing:
    """Coefficient blocks in 1,t,... then s,st,..., with s=+sqrt(895449)."""

    def __init__(self, k, f):
        self.k, self.f = k, f
        self.degree = 3**k
        self.cubic = PolynomialRing((1, 1) if k == 0 else (1, -3, 0, 1))
        self.one = self.cubic.one + (0,) * self.degree
        self.basis = tuple(tuple(int(i == j) for i in range(2 * self.degree))
                           for j in range(2 * self.degree))

    def mul(self, left, right):
        a, b = left[:self.degree], left[self.degree:]
        c, d = right[:self.degree], right[self.degree:]
        mul = self.cubic.mul
        return add(mul(a, c), scale(mul(b, d), self.f)) + add(mul(a, d), mul(b, c))

    def tau(self, value):
        return value[:self.degree] + scale(value[self.degree:], -1)

    def gamma(self, value):
        if not self.k:
            return value
        # t^4−4t²+2 reduces to 2−t−t².
        image = (2, -1, -1)
        a, b = value[:self.degree], value[self.degree:]
        return evaluate(self.cubic, a, image) + evaluate(self.cubic, b, image)

    def inverse(self, value):
        return solve([self.mul(value, e) for e in self.basis], self.one)


def evaluate(ring, polynomial, at):
    value = scale(ring.one, 0)
    for coefficient in reversed(polynomial):
        value = add(ring.mul(value, at), scale(ring.one, coefficient))
    return value


def power(ring, base, exponent):
    require(exponent >= 0, "invert the base before taking a negative power")
    value = ring.one
    while exponent:
        if exponent & 1:
            value = ring.mul(value, base)
        exponent >>= 1
        if exponent:
            base = ring.mul(base, base)
    return value


def extract_bases(raw, real):
    """Verify the frozen field map and express both PARI bases in the second representation."""
    d = real.degree
    pari = PolynomialRing(raw["FIELD_POLY"])
    require(pari.order == 2 * d, "field degree and tower layer disagree")
    s, t = (tuple(map(Fraction, raw[label])) for label in ("SQRT", "T"))
    require(pari.mul(s, s) == scale(pari.one, real.f) and
            not any(evaluate(pari, (*real.cubic.relation, 1), t)),
            "the frozen field images do not satisfy their equations")
    powers_t = [power(pari, t, i) for i in range(d)]
    images = powers_t + [pari.mul(s, value) for value in powers_t]
    # A nonsingular map with the advertised quadratic and cyclotomic relations
    # identifies the two rational fields. All later equality checks use (t,s).
    units = [solve(images, value) for value in raw["UNIT_BASIS"]]
    integers = [solve(images, value) for value in raw["INTEGRAL_BASIS"]]
    require(len(units) == 2*d - 1 and len(integers) == 2*d, "frozen PARI basis lengths disagree")
    require(all(coef.denominator == 1 for coef in solve(integers, real.one)), "integral basis does not contain 1")
    return units, integers


def extract_gauss(k, source, real):
    """Move frozen a(X)+w b(X) Gauss coordinates to the oriented real field."""
    q, d, order = 298483, 3**k, 3**(k+1)
    require((source["q"], source["n"], source["root_order"], source["quadratic_constant"]) ==
            (q, k, order, (q+1)//4), "wrong Gauss layer or Gauss sign basis")
    polynomial = [0] * (2*d+1)
    for i in (0, d, 2*d):
        polynomial[i] = 1
    ring = PolynomialRing(polynomial)
    x = ring.reduce((0, 1))
    inv = power(ring, x, order-1)
    real_t = add(x, inv)
    lower_basis = [power(ring, real_t, i) for i in range(d)]
    difference = add(power(ring, x, d), scale(power(ring, inv, d), -1))

    def parse(values):
        a, b = values["a"], values["b"]
        require(len(a) == len(b) == 2*d, "wrong Gauss coordinate lengths")
        # s_Gauss = s_real (X^d−X^−d)/3, w=(1+s_Gauss)/2.
        return add(a, scale(b, Fraction(1, 2))), scale(ring.mul(b, difference), Fraction(1, 6))

    a, b = parse(source["U"])
    require(all(evaluate(ring, block, inv) == block for block in (a, b)), "Gauss unit is not real")
    start = solve(lower_basis, a) + solve(lower_basis, b)
    roots = [start]
    for i in range(1, d):
        x_image = power(ring, x, 4**i % order)
        raw = solve(lower_basis, evaluate(ring, a, x_image)) + solve(lower_basis, evaluate(ring, b, x_image))
        require(raw == real.gamma(roots[-1]), "oriented fourth-power Gauss action disagrees")
        roots.append(raw)
    require(real.gamma(roots[-1]) == start, "cyclotomic action order mismatch")
    for u in roots:
        require(real.mul(u, real.tau(u)) == real.one and u != real.tau(u),
                "Gauss unit norm, orientation or non-torsion differs")
    return roots
