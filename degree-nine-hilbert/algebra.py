"""Exact polynomial operations for the matrix replay."""

def evaluate(coefficients, x):
    y = 0
    for c in reversed(coefficients):
        y = x*y+c
    return y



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
