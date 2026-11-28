"""Integer cyclotomic arithmetic and normalized real circular units."""

from math import gcd


def nonzero(poly):
    return [(i,c) for i,c in enumerate(poly) if c]


def cyclotomic(n,s):
    a=n//3
    numerator=[0]*(2*a*s+1)
    quotient=[0]*(2*a*(s-1)+1)
    for i in (0,a*s,2*a*s):
        numerator[i]=1
    for i in range(len(quotient)-1,-1,-1):
        c=numerator[i+2*a]
        quotient[i]=c
        for j in (0,a,2*a):
            numerator[i+j]-=c
    assert not any(numerator) and quotient[0]==quotient[-1]==1
    return quotient


class CyclotomicRing:
    def __init__(self,n,s):
        self.modulus=n*s
        self.polynomial=cyclotomic(n,s)
        self.d=len(self.polynomial)-1
        self.lower=nonzero(self.polynomial[:-1])
        self.one=[1]+[0]*(self.d-1)

    def reduce(self,coeff):
        d=self.d
        coeff=list(coeff)+[0]*max(0,d-len(coeff))
        for i in range(len(coeff)-1,d-1,-1):
            if c:=coeff[i]:
                for j,p in self.lower:
                    coeff[i-d+j]-=c*p
        return coeff[:d]

    def powers(self, terms):
        coefficients=[0]*self.modulus
        for e,c in terms:
            coefficients[e%self.modulus]+=c
        return self.reduce(coefficients)

    def mul(self,left,right):
        coefficients=[0]*(2*self.d-1)
        for i,a in nonzero(left):
            for j,b in nonzero(right):
                coefficients[i+j]+=a*b
        return self.reduce(coefficients)

    def product(self,factors):
        value=self.one
        for factor in factors:
            value=self.mul(value,factor)
        return value

    def aut(self, value, exponent):
        assert gcd(exponent,self.modulus)==1
        return self.powers((i*exponent,c) for i,c in nonzero(value))


def character(a,p):
    h=pow(a%p,(p-1)//2,p)
    assert h in (1,p-1)
    return 1 if h==1 else -1


def eta(ring, root_order, b):
    assert 1<=b<root_order and gcd(b,root_order)==1
    half=pow(2,-1,root_order)
    scale=ring.modulus//root_order
    return ring.powers((scale*((1-b)*half+j),1) for j in range(b))
