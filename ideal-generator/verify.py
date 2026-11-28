#!/usr/bin/env python3
"""Check an explicit generator of P^3 Q in the third 3-cyclotomic layer."""

import argparse
from hashlib import sha256
import json
from pathlib import Path
import sys


F, C, DEGREE = 895449, 223862, 27
ALPHA1 = (-5210,-11)
ALPHA2 = (9745595775151,-20619453606)


def require(ok,message):
    if not ok:
        raise ValueError(message)


def w_product(a,b):
    x,y = a
    u,v = b
    return x*u+C*y*v,x*v+y*u-y*v


def w_norm(a):
    x,y = a
    return x*x-x*y-C*y*y


def prime_power_root(p,k,r):
    require((r*r+r-C)%p==0 and (2*r+1)%p!=0,"expected a simple split-prime root")
    modulus = p
    for _ in range(1,k):
        candidates = [r+modulus*i for i in range(p)]
        modulus *= p
        lifts = [s for s in candidates if (s*s+s-C)%modulus==0]
        require(len(lifts)==1,"bad prime-power Hensel lift")
        r = lifts[0]
    return r,modulus


def crt(a,m,b,n):
    return a+m*((b-a)*pow(m,-1,n)%n)


def hnf(r,m):
    # Evaluation w -> r is a ring homomorphism modulo m. Its kernel has these columns.
    require((r*r+r-C)%m==0,"the HNF is not an ideal")
    return [[m,(-r)%m],[0,1]]


def base_ideal():
    alpha = w_product(ALPHA1,ALPHA2)
    p_root,p_mod = prime_power_root(2,9,0)
    q_root,q_mod = prime_power_root(5,3,1)
    r = crt(p_root,p_mod,q_root,q_mod)
    real_r = crt(p_root%8,8,1,5)
    require(w_norm(ALPHA1)==-512 and w_norm(ALPHA2)==-125 and w_norm(alpha)==64000,
            "wrong norm for the base principal generators")
    require((ALPHA1[0]+ALPHA1[1]*p_root)%p_mod==0 and (ALPHA2[0]+ALPHA2[1]*q_root)%q_mod==0,
            "wrong ideal direction for the two principal generators")
    require((alpha[0]+alpha[1]*r)%64000==0 and r%40==real_r,"principal lattice is not contained in I^3")
    # For the conjugate oriented primes the same principal factors must fail.
    require((ALPHA1[0]-ALPHA1[1]*(p_root+1))%p_mod!=0 and
            (ALPHA2[0]-ALPHA2[1]*(q_root+1))%q_mod!=0,"conjugate ideal control unexpectedly passed")
    return alpha,{"basis":"1,w with w=(sqrt(895449)-1)/2","P_hnf":hnf(0,2),"Q_hnf":hnf(1,5),
        "P9_hnf":hnf(p_root,p_mod),"Q3_hnf":hnf(q_root,q_mod),"I_hnf":hnf(real_r,40),
        "I_cubed_hnf":hnf(r,64000),"alpha_w_coefficients":alpha,"alpha_absolute_norm":64000,
        "P9_and_Q3_principal_by_index":True,"alpha_generates_I_cubed":True,
        "conjugate_ideal_control_rejected":True}


def real_cyclotomic_polynomial():
    # S_k(t)=zeta^k+zeta^-k with S_0=2 and S_1=t.
    old,current = [2],[0,1]
    for _ in range(1,DEGREE):
        shift = [0]+current
        for i,c in enumerate(old):
            shift[i] -= c
        old,current = current,shift
    current[0] += 1
    require(len(current)==DEGREE+1 and current[-1]==1,"bad real cyclotomic polynomial")
    return current


def multiply(a,b,polynomial):
    length = len(polynomial)-1
    coefficients = [0]*(2*length-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            coefficients[i+j] += x*y
    for i in range(len(coefficients)-1,length-1,-1):
        top = coefficients[i]
        for j,c in enumerate(polynomial[:-1]):
            coefficients[i-length+j] -= top*c
    return coefficients[:length]


def certificate(A,B,d,alpha,polynomial):
    a2,b2 = (multiply(x,x,polynomial) for x in (A,B))
    if [x-F*y for x,y in zip(a2,b2,strict=True)]!=[40*d*d]+[0]*(DEGREE-1):
        return {"norm_40":False}
    # A^2=40d^2+F B^2 in the real cyclotomic quotient.
    v = [4*F*x for x in b2]
    b_real = v.copy()
    v[0] += 40*d*d
    b_real[0] += 120*d*d
    real = multiply(A,v,polynomial)
    imag = multiply(B,b_real,polynomial)
    a,b = alpha
    U,V = 2*a-b,b
    alpha_norm = w_norm(alpha)
    denominator = d**3*alpha_norm
    trace = [divmod(U*x-V*F*y,denominator) for x,y in zip(real,imag,strict=True)]
    integral = all(remainder==0 for _,remainder in trace)
    check = {"norm_40":True,"relative_norm_Z":40**3//alpha_norm,"trace_in_Z_t":integral}
    if integral:
        check["trace_coefficients_low_first"] = [x for x,_ in trace]
    else:
        check["first_trace_nonintegral_coefficient"] = next(i for i,(_,r) in enumerate(trace) if r)
    return check


def verify(path):
    raw = path.read_bytes()
    data = json.loads(raw)
    polynomial = real_cyclotomic_polynomial()
    require((data["f"],data["layer"],data["degree"])==(F,3,54),"wrong candidate field")
    require(list(map(int,data["field_polynomial_low_first"]))==polynomial,"wrong cyclotomic polynomial")
    A,B,d = [int(x) for x in data["numerator_a"]],[int(x) for x in data["numerator_b"]],int(data["denominator"])
    require(d>0 and len(A)==len(B)==DEGREE,"wrong candidate denominator or coordinate dimensions")
    alpha,low = base_ideal()
    result = certificate(A,B,d,alpha,polynomial)
    require(result["norm_40"] and result["relative_norm_Z"]==1 and result["trace_in_Z_t"],
            "G did not satisfy the exact norm-and-trace certificate")
    conjugate = certificate(A,[-b for b in B],d,alpha,polynomial)
    require(conjugate["norm_40"] and not conjugate["trace_in_Z_t"],"invalid conjugate negative control")
    wrong = A.copy()
    wrong[0] += d
    require(not certificate(wrong,B,d,alpha,polynomial)["norm_40"],"invalid shifted negative control")
    return {"status":"EXACT_PRINCIPAL_GENERATOR_CHECKED","exit_code":0,"f":F,"layer":3,"degree":54,
            "candidate_sha256":sha256(raw).hexdigest(),"candidate_denominator":d,
            "checker_sha256":sha256(Path(__file__).read_bytes()).hexdigest(),"base_ideal":low,
            "real_cyclotomic_polynomial_low_first":polynomial,
            "relative_norm_G":40,"absolute_norm_G":40**27,"relative_trace_integral":True,
            "Z":"G^3/alpha","verified_identities":result,
            "negative_controls":{"conjugate_candidate":conjugate,"G_plus_one_norm_rejected":True},
            "conclusion":"(G)=P^3 Q after extension to K"}


if __name__=="__main__":
    if hasattr(sys,"set_int_max_str_digits"):
        sys.set_int_max_str_digits(0)
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("candidate",type=Path)
    ap.add_argument("--output",type=Path)
    args = ap.parse_args()
    result = verify(args.candidate)
    text = json.dumps(result,indent=2,sort_keys=True)+"\n"
    if args.output:
        with args.output.open("x") as stream:
            stream.write(text)
    else:
        print(text,end="")
