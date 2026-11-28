"""Check actual positive cyclotomic norms and the augmentation-lattice model."""
import json
from hashlib import sha256
from math import isqrt
from pathlib import Path
import sys


def save(path, data):
    stage=path.with_suffix(".tmp")
    stage.write_text(json.dumps(data,indent=2)+"\n")
    stage.replace(path)


class Cyclotomic:
    """Integer polynomial arithmetic modulo X^(2d)+X^d+1."""

    def __init__(self,n):
        self.d=3**n
        self.m=3*self.d
        self.one=self.from_terms([(0,1)])

    def from_terms(self,terms):
        d=self.d
        out=[0]*(2*d)
        for e,a in terms:
            e%=self.m
            if e<2*d:
                out[e]+=a
            else:
                out[e-2*d]-=a
                out[e-d]-=a
        return tuple(out)

    def mul(self,a,b):
        aa=[(i,x) for i,x in enumerate(a) if x]
        bb=[(j,y) for j,y in enumerate(b) if y]
        return self.from_terms((i+j,x*y) for i,x in aa for j,y in bb)

    def prod(self,items):
        out=self.one
        for el in items:
            out=self.mul(out,el)
        return out

    def substitute(self,a,exponent):
        return self.from_terms((i*exponent,x) for i,x in enumerate(a) if x)


def rank_mod3(rows):
    rows=[list(row) for row in rows]
    pivot=0
    for col in range(len(rows)):
        j=next((j for j in range(pivot,len(rows)) if rows[j][col]), None)
        if j is None:
            continue
        rows[pivot],rows[j]=rows[j],rows[pivot]
        v=rows[pivot]
        for i in range(pivot+1,len(rows)):
            r=rows[i]
            if r[col]:
                s=r[col]*v[col]%3
                rows[i]=[(a-s*b)%3 for a,b in zip(r,v,strict=True)]
        pivot+=1
    return pivot


def certificate_prime(m):
    for i in range(1,1000):
        p=m*i+1
        if p%2==0 or any(p%q==0 for q in range(3,isqrt(p)+1,2)):
            continue
        if pow(3,(p-1)//3,p)==1:
            continue
        x=next((pow(z,(p-1)//m,p) for z in range(2,p)
                if pow(z,(p-1)//3,p)!=1),None)
        assert x is not None and pow(x,m,p)==1 and pow(x,m//3,p)!=1
        return p,x
    raise ArithmeticError(f"no split prime found for order {m}")


def evaluate(poly,x,p):
    u=0
    for v in reversed(poly):
        u=(u*x+v)%p
    return u


def residue(X,pi,rho):
    d,m=X.d,X.m
    p,x=certificate_prime(m)
    mu=pow(x,d,p)
    dlog={pow(mu,j,p):j for j in range(3)}
    def ell(z):
        return dlog[pow(z,(p-1)//3,p)]
    xs=[pow(x,pow(4,i,m),p) for i in range(d)]
    pi_vals=[(2-y-pow(y,-1,p))%p for y in xs]
    pi_logs=[ell(z) for z in pi_vals]
    rho_logs=[ell(evaluate(rho,y,p)) for y in xs]
    assert all(evaluate(pi,y,p)==v for y,v in zip(xs,pi_vals,strict=True))
    assert rho_logs==[(pi_logs[(i+1)%d]-a)%3 for i,a in enumerate(pi_logs)]
    l3=ell(3)
    assert l3!=0 and sum(pi_logs)%3==l3
    rows=[tuple(rho_logs[i:]+rho_logs[:i]) for i in range(d)]
    rank=rank_mod3(rows)
    assert rank==d-1 and all(sum(row)%3==0 for row in rows)
    return {"p":p,"x":x,"mu3":mu,"log_3":l3,"pi_logs":pi_logs,"rho_logs":rho_logs,
            "rho_log_rank_mod3":rank,"mod3_relation_generator":[1]*d}


def augmentation(k,n):
    """Exact cycle differences and norm preimages in the integer augmentation lattice."""
    d=3**n
    r=3**k
    m=d//r
    def delta(v):
        return tuple(v[(i-r)%d]-v[i] for i in range(d))
    def norm(v):
        sums=[sum(v[j::r]) for j in range(r)]
        return tuple(sums[i%r] for i in range(d))
    def basis(i,j):
        return tuple(int(t==i)-int(t==j) for t in range(d))
    for j in range(r-1):
        preimage=basis(j,r-1)
        target=tuple(int(i%r==j)-int(i%r==r-1) for i in range(d))
        assert sum(preimage)==0 and norm(preimage)==target
    def lift_cycle_difference(y):
        # With v_j=0 at each cycle's first slot, integrate Delta v = y.
        v=[0]*d
        for j in range(r):
            for i in range(j+r,d,r):
                v[i]=v[i-r]-y[i]
        assert delta(v)==y
        return tuple(v)

    for j in range(r):
        for i in range(j+r,d,r):
            y=basis(i,j)
            w=lift_cycle_difference(y)
            assert norm(y)==(0,)*d
            corrected=tuple(m*w[z]-(sum(w) if z%r==0 else 0) for z in range(d))
            assert sum(corrected)==0 and delta(corrected)==tuple(m*z for z in y)
    e0=tuple(int(i==0) for i in range(d))
    generating=delta(e0)
    lift=lift_cycle_difference(generating)
    assert sum(lift)%m==1 and norm(generating)==(0,)*d
    return {"k":k,"n":n,"extension_degree":m,"H0_positive":[],"H1_positive":[m],
            "norm_fixed_basis_preimages_checked":r-1,
            "delta_cycle_difference_lifts_checked":d-r,
            "H1_generator_delta_e0_nonzero_coordinates":[[i,x] for i,x in enumerate(generating) if x],
            "preimage_augmentation_mod_degree":sum(lift)%m}


def main(out):
    levels=[]
    previous=None
    for n in range(5):
        X=Cyclotomic(n)
        d,m=X.d,X.m
        pi=X.from_terms([(0,2),(1,-1),(-1,-1)])
        rho=X.mul(X.from_terms((j,1) for j in range(4)),X.from_terms((-j,1) for j in range(4)))
        assert X.mul(rho,pi)==X.substitute(pi,4)
        orbit_pi=[X.substitute(pi,pow(4,i,m)) for i in range(d)]
        orbit_rho=[X.substitute(rho,pow(4,i,m)) for i in range(d)]
        assert X.prod(orbit_pi)==X.from_terms([(0,3)]) and X.prod(orbit_rho)==X.one
        if n:
            pi_old,rho_old=previous
            for i in range(d//3):
                j=d//3
                assert X.prod(orbit_pi[i::j])==X.substitute(pi_old,3*pow(4,i,m))
                assert X.prod(orbit_rho[i::j])==X.substitute(rho_old,3*pow(4,i,m))
            assert X.mul(rho,pi)!=X.substitute(pi,pow(4,-1,m))
        else:
            assert X.m==3 and rho==X.one and pi==X.from_terms([(0,3)])
        # The old monomial coordinates have length d (the next degree is 2d).
        previous=(pi,rho)
        levels.append({"n":n,"d":d,"root_order":m,"ring_modulus":"X^(2*d)+X^d+1",
                       "pi_coeffs_low_first":pi,"rho_coeffs_low_first":rho,
                       "absolute_norm_pi":3,"product_rho_orbit":1,
                       "relative_norm_uses_x_cubed":bool(n),"all_relative_labels_checked":d//3 if n else 0,
                       "reverse_gamma_negative_control":bool(n),"residue":residue(X,pi,rho)})
    pairs=[augmentation(k,n) for n in range(1,5) for k in range(n)]
    save(out/"positive.json",{"schema":1,"status":"EXACT_POSITIVE_NORMS_AND_AUGMENTATION_VERIFIED",
         "exit_code":0,"layers":levels,"pairs":pairs,
         "source_sha256":sha256(Path(__file__).read_bytes()).hexdigest(),
         "scope":"Exact polynomial norms and finite-field primitivity through layer 4; the general augmentation proof is separate."})
    print("Positive norms complete to n=4, ranks", [r["residue"]["rho_log_rank_mod3"] for r in levels],
          "split primes", [r["residue"]["p"] for r in levels],flush=True)


if __name__=="__main__":
    main(Path(sys.argv[1]).resolve())
