#!/usr/bin/env python3
"""Verify an explicit generator of Q at layer four by integer identities."""

import argparse
from fractions import Fraction
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
import runpy
import sys


F = 895449
C = (F-1)//4
ALPHA = (9745595775151,-20619453606)
DEGREE = 81


def require(ok,message):
    if not ok:
        raise ValueError(message)


def convolution(a,b):
    answer = [0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            answer[i+j] += x*y
    return answer


def real_polynomial():
    # t=(zeta+zeta^-1). Repeatedly cube the exponent via S_(3m)=S_m^3-3S_m.
    S = [0,1]
    for _ in range(4):
        old = S
        S = convolution(convolution(old,old),old)
        for i,c in enumerate(old):
            S[i] -= 3*c
    require(len(S)==DEGREE+1 and S[-1]==1,"wrong Chebyshev degree")
    S[0] += 1
    return S


def multiply(a,b,polynomial):
    coefficients = convolution(a,b)
    nonleading = [(i,c) for i,c in enumerate(polynomial[:-1]) if c]
    for k in range(len(coefficients)-1,DEGREE-1,-1):
        if coefficients[k]:
            for i,c in nonleading:
                coefficients[k-DEGREE+i] -= coefficients[k]*c
    return coefficients[:DEGREE]


def ideal_hnf(root,m):
    require((root*root+root-C)%m==0,"invalid local root")
    return [[m,(-root)%m],[0,1]]


def base_ideal():
    r,m = 1,5
    for _ in range(2):
        lifts = [s for i in range(5) if ((s:=r+i*m)**2+s-C)%(5*m)==0]
        require(len(lifts)==1,"nonsimple Hensel branch")
        r,m = lifts[0],5*m
    a,b = ALPHA
    norm = a*a-a*b-C*b*b
    require(norm==-125 and m==125 and (a+b*r)%m==0,"alpha does not generate Q^3")
    require((a-b*(r+1))%m!=0,"alpha also passed at the conjugate Hensel root")
    return {"basis":"1,w with w=(sqrt(895449)-1)/2", "alpha":list(ALPHA),"signed_norm":norm,
            "Q_hnf":ideal_hnf(1,5),"Q_cubed_hnf":ideal_hnf(r,m),
            "alpha_residue_mod_125":(a+b*r)%125,"wrong_conjugate_residue_mod_125":(a-b*(r+1))%125}


def read_candidate(raw,polynomial):
    data = json.loads(raw)
    for label,want in (("f",F),("layer",4),("degree",162)):
        if label in data:
            require(int(data[label])==want,f"invalid candidate {label}")
    if "field_polynomial_low_first" in data:
        require(list(map(int,data["field_polynomial_low_first"]))==polynomial,"incorrect candidate field polynomial")
    d = int(data.get("denominator",data.get("d",0)))
    require(d>0,"need a positive common denominator")
    arrays = []
    for name in ("a","b"):
        key = f"numerator_{name}"
        if key in data:
            values = [int(x) for x in data[key]]
        else:
            rational_vector = [Fraction(x)*d for x in data[name]]
            require(all(x.denominator==1 for x in rational_vector),"denominator does not clear the coordinate vector")
            values = [x.numerator for x in rational_vector]
        if name in data:
            require([Fraction(x) for x in data[name]]==[Fraction(x,d) for x in values],"inconsistent rational and integer coordinates")
        require(len(values)==DEGREE,"need 81 ascending coordinates per block")
        arrays.append(values)
    return *arrays,d


def certificates(A,B,d,polynomial):
    a2,b2 = (multiply(x,x,polynomial) for x in (A,B))
    norm_G = -5
    radicand = [x-F*y for x,y in zip(a2,b2,strict=True)]
    if radicand!=[norm_G*d*d]+[0]*(DEGREE-1):
        return {"norm_G_matches":False}
    # A^2=F B^2-5d^2. Expand the numerator of G^3, using this identity.
    coeff_A = [4*F*x for x in b2]
    coeff_B = coeff_A.copy()
    coeff_A[0] += norm_G*d*d
    coeff_B[0] += 3*norm_G*d*d
    cube_A = multiply(A,coeff_A,polynomial)
    cube_B = multiply(B,coeff_B,polynomial)
    a,b = ALPHA
    denominator = -125*d**3
    trace = [divmod((2*a-b)*x-b*F*y,denominator) for x,y in zip(cube_A,cube_B,strict=True)]
    nonintegral = [i for i,(_,r) in enumerate(trace) if r]
    answer = {"norm_G_matches":True,"norm_G":norm_G,"norm_G_cubed_over_alpha":norm_G**3//-125,
              "trace_integral":not nonintegral}
    if nonintegral:
        answer["trace_nonintegral_indexes"] = nonintegral
    else:
        answer["trace_coefficients_low_first"] = [x for x,_ in trace]
    return answer


def combine_principal_classes(third_verifier,third_candidate,descent):
    third = runpy.run_path(str(third_verifier))["verify"](third_candidate)
    require(third["status"]=="EXACT_PRINCIPAL_GENERATOR_CHECKED" and third["layer"]==3
            and third["base_ideal"]["alpha_generates_I_cubed"],"no independent P^3 Q principal generator")
    raw = descent.read_bytes()
    evidence = json.loads(raw)
    require(evidence["status"]=="PORTABLE_FINITE_DESCENT_CHECKED" and evidence["exit_code"]==0 and evidence["f"]==F,
            "invalid replayed finite descent receipt")
    third_kernel = {(i,j) for i,j in evidence["kernels_in_P_Q_coordinates"]["3"]}
    require(third_kernel=={(0,0),(3,1),(6,2)},"missing independently excluded pure P^3 axis")
    upper = {(i,j) for i,j in product(range(9),range(3)) if (3*i%9,0) in third_kernel}
    lower = {(3*i,j) for i,j in product(range(3),repeat=2)}
    require(upper==lower and len(upper)==9,"fourth-layer upper and lower groups do not match")
    return {"class_coordinates":{"basis":["P","Q"],"orders":[9,3]},
            "corestriction":"norm_{F4/F3}([P^iQ^j])=[P^(3i)Q^(3j)]",
            "lower_bound":"Q principal at F4 and P^3Q principal at F3, so P^3 principal at F4",
            "third_kernel":sorted(third_kernel),"fourth_kernel":sorted(upper),
            "third_certificate_sha256":third["candidate_sha256"],
            "trusted_third_descent_receipt_sha256":sha256(raw).hexdigest()}


def verify(candidate,prior=None):
    polynomial = real_polynomial()
    raw = candidate.read_bytes()
    A,B,d = read_candidate(raw,polynomial)
    base = base_ideal()
    proof = certificates(A,B,d,polynomial)
    require(proof["norm_G_matches"] and proof["norm_G_cubed_over_alpha"]==1 and proof["trace_integral"],
            "G failed the exact unit certificate")
    wrong = A.copy()
    wrong[0] += d
    shifted = certificates(wrong,B,d,polynomial)
    conjugate = certificates(A,[-b for b in B],d,polynomial)
    require(not shifted["norm_G_matches"] and conjugate["norm_G_matches"] and not conjugate["trace_integral"],
            "a negative candidate control was accepted")
    packet = {"status":"EXACT_FOURTH_LAYER_GENERATOR_CHECKED","exit_code":0,"f":F,"layer":4,"degree":162,
              "candidate_sha256":sha256(raw).hexdigest(),"checker_sha256":sha256(Path(__file__).read_bytes()).hexdigest(),
              "candidate_denominator":d,"polynomial_low_first":polynomial,"quadratic_base_ideal":base,
              "unit_certificate":proof,"signed_absolute_norm_G":(-5)**DEGREE,
              "negative_controls":{"G_plus_one":shifted,"tau_G":conjugate},"conclusion":"(G)=Q O_(F4)"}
    if prior:
        packet["complete_base_capitulation_kernel"] = combine_principal_classes(*prior)
    return packet


def main():
    if hasattr(sys,"set_int_max_str_digits"):
        sys.set_int_max_str_digits(0)
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--candidate",type=Path,required=True)
    ap.add_argument("--output",type=Path)
    ap.add_argument("--prior",type=Path,nargs=3,metavar=("L3_VERIFIER","L3_CANDIDATE","DESCENT_RECEIPT"))
    args = ap.parse_args()
    result = verify(args.candidate,args.prior)
    text = json.dumps(result,indent=2,sort_keys=True)+"\n"
    if args.output:
        args.output.parent.mkdir(parents=True,exist_ok=True)
        with args.output.open("x") as stream:
            stream.write(text)
    else:
        print(text,end="")


if __name__=="__main__":
    main()
