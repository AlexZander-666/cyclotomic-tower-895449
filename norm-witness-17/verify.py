"""Replay the directed simple divisor and exact norm without a class-group oracle."""
from argparse import ArgumentParser
from fractions import Fraction
from hashlib import sha256
from importlib.util import module_from_spec,spec_from_file_location
from itertools import product
import json
from math import isqrt
from pathlib import Path

HERE=Path(__file__).resolve().parent
def digest(path):
    return sha256(path.read_bytes()).hexdigest()


spec = spec_from_file_location("rational_polynomial_ring", HERE/"ring.py")
R = module_from_spec(spec)
spec.loader.exec_module(R)


N=79
Q=17
G=[-17,3,1]
NUMERATOR=[(23,35),(-5,-15),(-1,-3)]

def orientation(classes):
    """Certify sigma(t)=T²+3T−17 by integer sums in Q(zeta_79)."""
    group=classes[0]
    t=[int(k in group) for k in range(N)]
    t2=[0]*N
    for a,b in product(group,repeat=2):
        t2[(a+b)%N]+=1
    sigma_class={(40*a)%N for a in group}
    assert sigma_class==set(classes[2]) and pow(2,-1,N)==40
    s=[int(k in sigma_class) for k in range(N)]
    diff=[x+3*y-z-17*(i==0) for i,(x,y,z) in enumerate(zip(t2,t,s,strict=True))]
    assert len(set(diff))==1   # The all-ones vector is Phi_79.
    return diff[0]

def prime(n):
    return n>=2 and all(n%d for d in range(2,isqrt(n)+1))

def poly(c,x):
    v=0
    for atom in reversed(c):
        v=v*x+atom
    return v

def hensel(c,s,q):
    roots=[u for u in range(s,q*q,q) if poly(c,u)%(q*q)==0]
    assert len(roots)==1
    return roots[0]

def compute():
    cubic,chosen,classes=R.cubic_period(N)
    assert chosen==2 and cubic==[41,-26,1,1]
    coset_relation=orientation(classes)
    multiplication=lambda a,b:R.times_poly(a,b,cubic)
    T=[R.ZERO,R.ONE,R.ZERO]
    sigma=[(g,0) for g in G]

    def substitute(coefficients,arg):
        result=[R.ZERO]*3
        for c in reversed(coefficients):
            result=multiplication(result,arg)
            result[0]=R.add(result[0],c)
        return result

    sigma2=substitute(sigma,sigma)
    assert sigma!=T and sigma2!=T and sigma2!=sigma and substitute(sigma2,sigma)==T
    assert substitute([(c,0) for c in cubic],sigma)==[R.ZERO]*3
    x=[tuple(Fraction(c,Q) for c in p) for p in NUMERATOR]
    sigx=substitute(x,sigma)
    sig2x=substitute(x,sigma2)
    actual=multiplication(multiplication(x,sigx),sig2x)
    assert actual==[R.EPS,R.ZERO,R.ZERO]
    basis=[[R.ONE if i==j else R.ZERO for i in range(3)] for j in range(3)]
    M=list(zip(*(multiplication(NUMERATOR,v) for v in basis),strict=True))
    norm=R.det(M)
    assert norm==(Q**3,Q**3)
    abs_norm=norm[0]**2-2*norm[1]**2
    assert abs_norm==-(Q**6)

    roots_r=[r for r in range(Q) if (r*r-2)%Q==0]
    roots_t=[t for t in range(Q) if poly(cubic,t)%Q==0]
    assert roots_r==[6,11] and roots_t==[1,4,11]
    records=[]
    for (r,t) in product(roots_r,roots_t):
        lift_r=hensel([-2,0,1],r,Q)
        lift_t=hensel(cubic,t,Q)
        b=poly([v[0]+v[1]*lift_r for v in NUMERATOR],lift_t)%(Q**2)
        valuation_at_least=0 if b%Q else (1 if b else 2)
        records.append({"r":r,"t":t,"r_lift":lift_r,"t_lift":lift_t,
                        "numerator_mod_289":b,"numerator_valuation":valuation_at_least})
    assert sum(rec["numerator_valuation"] for rec in records)==6
    nz=[rec for rec in records if rec["numerator_valuation"]!=1]
    assert [(r["r"],r["t"],r["numerator_valuation"]) for r in nz]==[(6,4,0),(6,11,2)]
    # sigma P is the evaluation at the inverse image of the root under sigma(t).
    P=(6,11)
    sigmaP=(6,4)
    assert poly(G,sigmaP[1])%Q==P[1]
    assert poly(G,P[1])%Q!=sigmaP[1]
    cubic_disc=cubic[2]**2*cubic[1]**2-4*cubic[1]**3-4*cubic[2]**3*cubic[0]-27*cubic[0]**2+18*cubic[2]*cubic[1]*cubic[0]
    assert cubic_disc==N*N
    tensor_disc=8**3*cubic_disc**2
    assert tensor_disc%Q

    screening=[]
    for ell in range(2,Q+1):
        if not prime(ell):
            continue
        k_character=pow(2,(ell-1)//2,ell) if ell!=2 else None
        h_character=pow(ell,(N-1)//3,N)
        split=(k_character==1 and h_character==1)
        screening.append({"q":ell,"quadratic_euler_symbol":k_character,
                          "cubic_euler_value_mod79":h_character,"splits_completely":split})
    assert [v["q"] for v in screening if v["splits_completely"]]==[Q]
    pi_rational_norm=5**2-2*2**2
    assert pi_rational_norm==Q and (5+2*P[0])%Q==0
    pi_residue=5+2*9
    assert 9**2%N==2 and pow(1+9,26,N)==1 and pow(pi_residue,26,N)!=1
    assert pow(7,26,N)!=1
    return {"status":"DIRECTED_SIMPLE_DIVISOR_AND_EXACT_NORM_VERIFIED","exit_code":0,
            "conductor":79,"q":17,"minimum_full_split_q":17,"numerator_coordinates":NUMERATOR,
            "coefficient_basis":"a+b*r, r^2=2, ascending t degree",
            "polynomial_t":cubic,"denominator":Q,
            "sigma_t":G,"sigma2_t":[int(pair[0]) for pair in sigma2],"sigma_cyclotomic_exponent":40,
            "cyclotomic_orientation_difference_constant":coset_relation,
            "relative_norm":[int(i) for i in actual[0]],"absolute_norm_numerator":abs_norm,
            "basis_discriminant":tensor_disc,"prime_support":{"P":P,"sigmaP":sigmaP},
            "hensel_mod289_and_valuation_rows":records,"split_prime_screen":screening,
            "nonprincipal_control":{"bottom_generator":[5,2],"bottom_generator_norm":pi_rational_norm,
                                     "ramified_residue":pi_residue,"power_26":pow(pi_residue,26,N)},
            "source_sha256":digest(Path(__file__)),
            "scope":"Exact norm, oriented divisor, and complete splitting screen through 17."}


if __name__=="__main__":
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("output",type=Path)
    args=parser.parse_args()
    with args.output.open("x") as fp:
        json.dump(compute(),fp,indent=2,sort_keys=True)
        fp.write("\n")
    print("exact norm, split-prime prefix, and directed simple divisor verified",flush=True)
