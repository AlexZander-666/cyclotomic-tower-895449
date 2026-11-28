"""Arithmetic and certificate parsers for the split-cube conductor prefix."""

from fractions import Fraction
import json
from math import gcd, isqrt, prod


def require(condition, why):
    if not condition:
        raise ArithmeticError(why)


def is_prime(n):
    return n>=2 and all(n % d for d in range(2,isqrt(n)+1))



def screen(ell):
    roots=[r for r in range(ell) if r*r%ell==2]
    powers=[pow(1+r,(ell-1)//3,ell) for r in roots]
    require((not roots or len(roots)==2) and (not powers or (powers[0]==1)==(powers[1]==1)),
            "split root or cube consistency")
    return {"ell":ell, "roots_sqrt2":roots, "chi_values_on_epsilon":powers,
            "passes_split_cube_screen":bool(powers and powers[0]==1)}


def read_output(body,ell):
    entries={}
    for line in body.decode().splitlines():
        tag,*data=line.split("|")
        require(tag not in entries, "duplicate GP result lines")
        if tag=="MULTIPLIER":
            entries[tag]=[data[0],*[json.loads(x) for x in data[1:]]]
        else:
            entries[tag]=[json.loads(x) for x in data]
    require(set(entries)=={"PARI","FIELDS","BASE","UPPER","CLASSES","INTEGRAL_BASIS","MULTIPLIER","TERMINAL"},
            "missing GP terminal or exact ideal data")
    require(entries["PARI"]==[[2,15,4]],"unexpected PARI version")
    conductor,classification=entries["TERMINAL"]
    require(conductor==ell and classification in (1,3),"bad terminal classification")
    cubic,sextic,discriminant,h,factors=entries["FIELDS"]
    require(len(cubic)==4 and len(sextic)==7 and discriminant==8**3*ell**4
            and h==prod(factors),"wrong conductor/group data")
    ideal,cube,coordinates,generator,pair,pair_generator=entries["UPPER"]
    ideal0,gen0=entries["BASE"]
    require(prod(row[i] for i,row in enumerate(ideal))==ell
            and prod(row[i] for i,row in enumerate(cube))==ell**3
            and prod(row[i] for i,row in enumerate(pair))==ell**2
            and any(coordinates)==(classification==1),
            "ideal norms or principal status do not match")
    generators,conjugate_coordinates=entries["CLASSES"]
    require(all((a+b)%q==0 and 3*a%q==0
                for a,b,q in zip(coordinates,conjugate_coordinates,factors,strict=True)),
            "three-torsion or conjugate relation failed")
    abs_norm, characteristic, tower_multiplier=entries["MULTIPLIER"]
    if classification==3:
        require(abs(Fraction(abs_norm))==ell
                and all(Fraction(q).denominator==1 for q in characteristic)
                and characteristic[-1]=="1",
                "principal generator does not have the stated norm or integrality")
    return {"ordinary_class_number":h,"ordinary_class_invariants":factors,
            "certified_cubic_polynomial_low_first":cubic,"sextic_polynomial_low_first":sextic,
            "sextic_discriminant":discriminant,"sextic_integral_basis_coefficients_low_first":entries["INTEGRAL_BASIS"][0],
            "base_prime_HNF":ideal0,"base_prime_generator":gen0,
            "oriented_upper_prime_HNF":ideal,"upper_prime_cube_HNF":cube,
            "upper_prime_coordinates":coordinates,"conjugate_prime_coordinates":conjugate_coordinates,
             "class_generator_HNFs":generators,"upper_principal_multiplier":generator,
            "upper_multiplier_abs_field_norm_signed":abs_norm,
            "upper_multiplier_characteristic_polynomial_low_first":characteristic,
            "upper_multiplier_tower_coef_low_first_cubic_then_sqrt2":tower_multiplier,
            "ramified_pair_HNF":pair,"ramified_pair_generator":pair_generator,
            "is_principal":classification==3,"vertical_unit_norm_index":classification}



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

def reconstruct(ring,element,coordinate,generators):
    original=element
    exact=ring.reduce([(-1)**coordinate[-1]])
    assert coordinate[-1] in (0,1)
    for v,e in zip(generators,coordinate[:-1],strict=True):
        for _ in range(abs(e)):
            if e>=0:
                exact=ring.mul(exact,v)
            else:
                original=ring.mul(original,v)
    assert exact==original

def check(ell,hpoly,data):
    assert data["pari"]==[2,15,4] and data["s"]==ell
    assert data["base_bnfcertify"]==data["upper_bnfcertify"]==1 and data["base_class_number"]==1
    assert data["base_poly"]==[-2,0,1]
    base,upper=[Ring(data[key]) for key in ("base_poly","upper_poly")]
    r,t,g=([Fraction(x) for x in data[k]] for k in ("base_w_in_upper","t_in_upper","sigma_in_upper"))
    assert upper.degree==6 and not any(upper.eval(hpoly,t)) and upper.mul(r,r)==upper.reduce([2])
    g2=upper.eval(g,g)
    assert not any(upper.eval(upper.polynomial,g)) and upper.eval(g2,g)==upper.x
    assert upper.eval(r,g)==r and upper.eval(t,g)!=t
    assert len({tuple(v) for v in (upper.x,g,g2)})==3
    fundamental=list(map(Fraction,data["base_fundamental_unit"]))
    # Both sum and difference orientations of the actual fundamental unit
    # are compared to epsilon, and are certified up to inversion and sign.
    K=[1,1]
    inverse=[-1,1]
    assert base.mul(K,inverse)==base.one
    relation=next((e,b) for e,u in ((1,K),(-1,inverse)) for b in (0,1)
                  if fundamental==[(-1)**b*x for x in u])
    units=[list(map(Fraction,c)) for c in data["upper_signed_fundamental_system"]]
    assert len(units)==6 and units[0]==upper.reduce([-1])
    original=data["norms_in_base_signed_coordinates"]
    normalized=[]
    for u,raw,coord in zip(units,data["norms_in_base_power_basis"],original,strict=True):
        actual=upper.mul(upper.mul(u,upper.eval(u,g)),upper.eval(u,g2))
        assert actual==upper.eval(raw,r)
        exp,sign=coord
        adjusted=[exp*relation[0],(sign+exp*relation[1])%2]
        reconstruct(base,raw,adjusted,[K])
        normalized.append(adjusted)
    assert normalized[0]==[0,1]
    reconstruct(upper,upper.eval(fundamental,r),data["upper_epsilon_signed_coordinates"],units[1:])
    idx=gcd(*(c[0] for c in normalized))
    assert idx==data["unit_index_by_certified_norms"] and idx in (1,3)
    return idx,normalized
