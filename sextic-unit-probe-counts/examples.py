#!/usr/bin/env python3
"""Recompute finite-field prime orbits for the two sextic Jordan types."""

from itertools import product
from math import isqrt


def require(condition, why):
    if not condition:
        raise ArithmeticError(why)


def is_prime(n):
    return n >= 2 and all(n % d for d in range(2,isqrt(n)+1))


def legendre(x,p):
    return 0 if x%p == 0 else (1 if pow(x,(p-1)//2,p) == 1 else -1)


def exact_rank(rows):
    count = sum(all(sum(x*y for x,y in zip(row,v)) % 3 == 0 for row in rows)
                for v in product(range(3), repeat=5))
    return {1:5,3:4,9:3,27:2,81:1,243:0}[count]


def prime_orbit(s,p,z):
    m = 9*s
    require(is_prime(p) and (p-1)%m == 0 and pow(z,m,p) == 1
            and pow(z,m//3,p) != 1 and pow(z,m//s,p) != 1,"invalid splitting basis")
    kernel = [a for a in range(1,m) if a%9 in (1,8) and legendre(a,3)*legendre(a,s) == 1]
    require(len(kernel) == s-1,"wrong fixed kernel")
    tau = next(a for a in range(1,m) if a%9 == 1 and legendre(a,s) == -1)
    mu = pow(z,m//3,p)
    table = {1:0,mu:1,mu*mu%p:2}
    rows = []
    for e in (1,4,16,tau,4*tau,16*tau):
        w = pow(z,e,p)
        powers = [pow(w,k,p) for k in range(m)]
        t = (powers[s]+powers[-s]) % p
        r = sum(legendre(a,s)*(powers[(9*a+m//3)%m]-powers[(9*a-m//3)%m])
                for a in range(1,s)) % p
        require((t**3-3*t+1)%p == (r*r-3*s)%p == 0,"specialization is not a field embedding")
        eta = [sum(powers[(s*j*g)%m] for j in (4,5))%p for g in (1,4)]
        beta = []
        for g in (1,4,16):
            value = 1
            for a in kernel:
                value = value*(1-powers[(a*g)%m]) % p
            beta.append(value)
        generating_values = eta+beta
        logs = [table[pow(x,(p-1)//3,p)] for x in generating_values]
        rows.append({"exponent":e,"t":t,"r_signed_gauss":r,
                     "basis_residues":generating_values,"character":logs})
    rank = exact_rank([row["character"] for row in rows])
    return {"p":p,"zeta_m":z,"mu3":mu,"rows":rows,"rank":rank}
