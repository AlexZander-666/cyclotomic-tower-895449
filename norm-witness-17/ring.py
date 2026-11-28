"""Small exact ring arithmetic for a cubic period over Q(sqrt(2))."""

from itertools import permutations


def add(a,b):
    return tuple(x+y for x,y in zip(a,b,strict=True))

def mul(a,b):
    x,y=a
    u,v=b
    return x*u+2*y*v,x*v+y*u

ZERO=(0,0)
ONE=(1,0)
EPS=(1,1)

def times_poly(a,b,mod):
    v=[ZERO]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            v[i+j]=add(v[i+j],mul(x,y))
    for i in range(len(v)-1,2,-1):
        for j,x in enumerate(mod[:-1]):
            v[i-3+j]=add(v[i-3+j],mul((-x,0),v[i]))
    return v[:3]+[ZERO]*max(0,3-len(v))

def det(m):
    total=ZERO
    for perm in permutations(range(len(m))):
        term=ONE
        inv=sum(a>b for j,a in enumerate(perm) for b in perm[j+1:])
        for i,j in enumerate(perm):
            term=mul(term,m[i][j])
        total=add(total,mul(((-1)**inv,0),term))
    return total

def cubic_period(ell):
    powers={pow(x,3,ell) for x in range(1,ell)}
    assert len(powers)==(ell-1)//3 and -1%ell in powers
    gen=next(x for x in range(1,ell) if x not in powers)
    classes=[sorted({pow(gen,i,ell)*x%ell for x in powers}) for i in range(3)]
    assert sorted(sum(classes,[]))==list(range(1,ell))
    def conv(v,u):
        c=[0]*ell
        for i,a in enumerate(v):
            if a:
                for j,b in enumerate(u):
                    if b:
                        c[(i+j)%ell]+=a*b
        return c
    def scalar(v):
        assert len(set(v[1:]))==1
        return v[0]-v[1]
    a,b,c=[[int(i in coset) for i in range(ell)] for coset in map(set,classes)]
    ab,bc,ca=conv(a,b),conv(b,c),conv(c,a)
    p=[-scalar(conv(ab,c)),scalar([sum(row) for row in zip(ab,bc,ca,strict=True)]),1,1]
    assert scalar([sum(row) for row in zip(a,b,c,strict=True)])==-1
    return p,gen,classes
