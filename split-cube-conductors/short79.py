#!/usr/bin/env python3
"""Verify the 79 principal ramified ideal witness without using a class group."""

import json


def require(cond,why):
    if not cond:
        raise ArithmeticError(why)


def mul(a,b):
    work=[[0]*5 for _ in range(2)]
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            sign,d=i//3+j//3,i%3+j%3
            work[sign%2][d]+=x*y*(2 if sign==2 else 1)
    for row in work:
        for i in (4,3):
            v=row[i]
            row[i-1]-=v
            row[i-2]+=26*v
            row[i-3]-=41*v
    return work[0][:3]+work[1][:3]


def matmul(A,B):
    return [[sum(x*y for x,y in zip(row,col)) for col in zip(*B)] for row in A]


def main():
    a=[-3,0,0,17,-3,-1]  # -3+sqrt(2)*(17-3*t-t^2)
    basis=[[int(i==j) for i in range(6)] for j in range(6)]
    M=list(map(list,zip(*(mul(a,e) for e in basis))))
    powers=[basis]
    for _ in range(6):
        powers.append(matmul(powers[-1],M))
    traces=[sum(row[i] for i,row in enumerate(P)) for P in powers]
    descending=[1]
    for k in range(1,7):
        numerator=-sum(descending[k-i]*traces[i] for i in range(1,k+1))
        c,rem=divmod(numerator,k)
        require(rem==0,"nonintegral characteristic coefficient")
        descending.append(c)
    chi=descending[::-1]
    require(chi==[79,4266,-2133,-732,29,18,1],"incorrect characteristic polynomial")
    t,r,ell=26,9,79
    require((t**3+t*t-26*t+41)%ell==0 and r*r%ell==2
            and (-3+r*(17-3*t-t*t))%ell==0
            and (-3-r*(17-3*t-t*t))%ell!=0,
            "wrong reduction at the two ramified primes")
    print(json.dumps({"status":"EXACT_79_SHORT_IDEAL_CHECKED","exit_code":0,
                       "tower_basis":[-3,0,0,17,-3,-1],"characteristic_polynomial_low_first":chi,
                       "signed_absolute_norm":79,"root_t_at_79":t,"root_sqrt_2":r},indent=2,sort_keys=True))


if __name__=="__main__":
    main()
