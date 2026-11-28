"""Small exact arithmetic in a monic polynomial field, coefficients low first."""
from fractions import Fraction


class PolynomialField:
    def __init__(self, modulus):
        assert modulus[-1] == 1
        self.modulus = tuple(modulus)
        self.degree = len(modulus) - 1
        self.one = self.element([1])
        self.x = self.element([0, 1])

    def element(self, value):
        assert len(value) <= self.degree
        return tuple(map(Fraction, value)) + (Fraction(0),) * (self.degree - len(value))

    def add(self, a, b):
        return tuple(x + y for x, y in zip(a, b, strict=True))

    def neg(self, a):
        return tuple(-x for x in a)

    def mul(self, a, b):
        n = self.degree
        value = [Fraction(0)] * (2*n - 1)
        for i, x in enumerate(a):
            for j, y in enumerate(b):
                value[i+j] += x*y
        for k in range(2*n - 2, n-1, -1):
            for i, a_i in enumerate(self.modulus[:-1]):
                value[k-n+i] -= a_i * value[k]
        return tuple(value[:n])

    def at(self, polynomial, value):
        result = self.element([])
        for coefficient in reversed(polynomial):
            result = self.add(self.mul(result, value), self.element([coefficient]))
        return result

    def relative_norm(self, value, sigma):
        sigma2 = self.at(sigma, sigma)
        return self.mul(self.mul(value, self.at(value, sigma)), self.at(value, sigma2))
