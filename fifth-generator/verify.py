#!/usr/bin/env python3
"""Verify a supplied fifth-layer generator in exact real cyclotomic coordinates."""

import argparse
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import product
import json
from math import gcd,isqrt
from pathlib import Path
import runpy
import sys
import time

F = 895449
C = (F-1)//4
ALPHA = (-5210,-11)
TICK = time.monotonic()


def require(ok,msg):
    if not ok:
        raise ValueError(msg)


def progress(msg):
    print(f"{time.monotonic()-TICK:.3f} s {msg}",file=sys.stderr,flush=True)


def add(a,b):
    return [x+y for x,y in zip(a,b,strict=True)]


def scale(k,a):
    return [k*x for x in a]


def convolution(a,b):
    # Evaluate at a power of 256 with enough room for every signed coefficient.
    slots = len(a)+len(b)-1
    height = max(map(abs,a)).bit_length()+max(map(abs,b)).bit_length()
    width = (height+min(len(a),len(b)).bit_length()+9)//8
    def pack(coefficients):
        positive = b"".join(max(x,0).to_bytes(width,"little") for x in coefficients)
        negative = b"".join(max(-x,0).to_bytes(width,"little") for x in coefficients)
        return int.from_bytes(positive,"little")-int.from_bytes(negative,"little")
    mask = (1<<(8*slots*width))-1
    buffer = (pack(a)*pack(b)&mask).to_bytes(slots*width,"little")
    base = 1<<(8*width)
    result,carry = [],0
    for i in range(0,len(buffer),width):
        digit = int.from_bytes(buffer[i:i+width],"little")+carry
        carry = digit>=base//2
        result.append(digit-base if carry else digit)
    return result


class Real:
    def __init__(self,layer):
        self.d = 3**layer
        S = [0,1]
        for _ in range(layer):
            S3 = convolution(convolution(S,S),S)
            for j,x in enumerate(S):
                S3[j] -= 3*x
            S = S3
        S[0] += 1
        require(len(S)==self.d+1 and S[-1]==1,"invalid monic real cyclotomic polynomial")
        self.polynomial = S
        self.reduce_terms = [(self.d-i,c) for i,c in enumerate(S[:-1]) if c]

    def constant(self,c):
        return [c]+[0]*(self.d-1)

    def norm(self,a,b):
        return add(self.mul(a,a),scale(-F,self.mul(b,b)))

    def mul(self,a,b):
        result = convolution(a,b)
        for i in range(len(result)-1,self.d-1,-1):
            c = result[i]
            if c:
                for delta,u in self.reduce_terms:
                    result[i-delta] -= c*u
        return result[:self.d]+[0]*max(0,self.d-len(result))

    def substitute(self,coefficients,inner):
        output = [0]
        for c in reversed(coefficients):
            output = convolution(output,inner)
            output[0] += c
        while len(output)>1 and not output[-1]:
            output.pop()
        require(len(output)<=self.d,"unexpected reduction in strict lower-layer embedding")
        return output+[0]*(self.d-len(output))

    def lift(self,lower,number):
        a,b,d = number
        require(self.d==3*lower.d,"embeddings are implemented one layer at a time")
        # Since S_(3j)=S_j(t^3-3t), the minimal polynomial maps to this modulus.
        inner = [0,-3,0,1]
        embedded = [0]
        for c in reversed(lower.polynomial):
            embedded = convolution(embedded,inner)
            embedded[0] += c
            while len(embedded)>1 and not embedded[-1]:
                embedded.pop()
        require(embedded==self.polynomial,"moduli fail exact adjacent-layer composition")
        return self.substitute(a,inner),self.substitute(b,inner),d

    def cube_using_norm(self,a,b,d,norm):
        four_F_b2 = scale(4*F,self.mul(b,b))
        return (self.mul(a,add(four_F_b2,self.constant(norm*d*d))),
                self.mul(b,add(four_F_b2,self.constant(3*norm*d*d))),d**3)


def limit(numerator,denominator):
    remaining = abs(denominator)
    for c in numerator:
        remaining = gcd(remaining,c)
        if remaining==1:
            break
    return abs(denominator)//remaining


def vector_digest(vector):
    return sha256(("\n".join(map(str,vector))+"\n").encode()).hexdigest()


def candidate(path,layer,field):
    raw = path.read_bytes()
    x = json.loads(raw)
    require((x["f"],x["layer"],x["degree"])==(F,layer,2*field.d),"candidate has the wrong field")
    require(list(map(int,x["field_polynomial_low_first"]))==field.polynomial,"candidate has the wrong minimal polynomial")
    d = int(x["denominator"])
    nums = [[int(y) for y in x["numerator_"+name]] for name in ("a","b")]
    require(d>0 and all(len(v)==field.d for v in nums),"wrong candidate denominator or length")
    for name,v in zip(("a","b"),nums,strict=True):
        if name in x:
            require([Fraction(y) for y in x[name]]==[Fraction(y,d) for y in v],"candidate coordinates disagree")
    return (nums[0],nums[1],d),sha256(raw).hexdigest()


def base_P():
    a,b = ALPHA
    norm = a*a-a*b-C*b*b
    roots = [r for r in range(0,512,2) if (r*r+r-C)%512==0]
    require(norm==-512 and len(roots)==1 and (a+b*roots[0])%512==0,"incorrect principal power for P")
    require((a-b*(roots[0]+1))%512!=0,"alpha1 also belongs to conjugate P^9")
    return {"norm_alpha1":norm,"alpha1_a_b":ALPHA,"P9_HNF_columns":[[512,(-roots[0])%512],[0,1]],
            "selected_root_mod_512":roots[0],"conjugate_alpha1_residue_mod_512":(a-b*(roots[0]+1))%512}


def degree_certificate():
    q = F//3
    require(F==3*q and F%4==1 and q>3 and q%2==1 and all(q%i for i in range(3,isqrt(q)+1,2)),
            "quadratic discriminant is not squarefree and prime to the tower outside 3")
    return {"quadratic_discriminant":F,"ramified_prime_excluded_from_3_cyclotomic_field":q,
            "real_cyclotomic_degrees":[27,81,243],"compositum_degrees":[54,162,486],
            "proof":"F is quadratic and ramified at q; the 3-power cyclotomic field is unramified at q"}


def preflight(H3,G4):
    f3,f4 = Real(3),Real(4)
    H,h = candidate(H3,3,f3)
    G,g = candidate(G4,4,f4)
    A,B,x = f4.lift(f3,H)
    U,V,y = G
    require(f4.norm(A,B)==f4.constant(40*x*x) and f4.norm(U,V)==f4.constant(-5*y*y),"wrong lower-layer norm")
    # eta=H3/G4=-(H3*tau G4)/5 at the oriented embeddings.
    a = add(scale(-1,f4.mul(A,U)),scale(F,f4.mul(B,V)))
    b = add(f4.mul(A,V),scale(-1,f4.mul(B,U)))
    d = 5*x*y
    g0 = gcd(d,*a,*b)
    eta = ([v//g0 for v in a],[v//g0 for v in b],d//g0)
    require(f4.norm(*eta[:2])==f4.constant(-8*eta[2]**2),"eta does not have relative norm -8")
    eta_trace = alpha_trace(f4.cube_using_norm(*eta,-8))
    evidence = {"layer3_generator_sha256":h,"layer4_generator_sha256":g,"norm_H3":40,"norm_G4":-5,"norm_eta":-8,
                "eta_denominator":eta[2],"eta_numerator_a_sha256":vector_digest(eta[0]),
                "eta_numerator_b_sha256":vector_digest(eta[1]),"P9_base":base_P(),
                "eta_cubed_over_alpha":eta_trace,"degree_certificate":degree_certificate(),
                "exact_adjacent_embedding":"t_n=t_(n+1)^3-3t_(n+1)"}
    return f4,eta,evidence


def trace_limit_from_eta(field,cube,eta):
    l,r,n = cube
    a,b,d = eta
    x = scale(2,field.mul(l,a))
    y = scale(2*F,field.mul(r,b))
    denominator = -8*n*d
    pos = add(x,scale(-1,y)); neg = add(x,y)
    bound,pos_control = limit(pos,denominator),limit(neg,denominator)
    require(bound==1 and pos_control==8,"third-power trace or denominator-8 control failed")
    return {"norm_ratio":1,"positive_trace_denominator":bound,"conjugate_trace_denominator":pos_control,
            "integral_trace_sha256":vector_digest([z//denominator for z in pos])}


def alpha_trace(number):
    a,b,d = number
    x,y = ALPHA
    u = scale(2*x-y,a)
    v = scale(F*y,b)
    denominator = -512*d
    pos = add(u,scale(-1,v)); neg = add(u,v)
    bound,control = limit(pos,denominator),limit(neg,denominator)
    require(bound==1 and control==512,"trace after division by alpha1 or denominator-512 control failed")
    return {"norm_ratio":1,"positive_trace_denominator":bound,"conjugate_trace_denominator":control,
            "integral_trace_sha256":vector_digest([z//denominator for z in pos])}


def layers(public,descent,H3,G4):
    evidence = descent.read_bytes()
    x = json.loads(evidence)
    require(x["status"]=="PORTABLE_FINITE_DESCENT_CHECKED" and x["exit_code"]==0 and x["f"]==F,
            "missing genuine finite descent evidence")
    raw = x["kernels_in_P_Q_coordinates"]
    two = {tuple(v) for v in raw["2"]}
    three = {tuple(v) for v in raw["3"]}
    require(two=={(0,0)} and three=={(0,0),(3,1),(6,2)},"wrong earlier kernels")
    third = runpy.run_path(str(public/"ideal-generator/verify.py"))["verify"](H3)
    require(third["status"]=="EXACT_PRINCIPAL_GENERATOR_CHECKED" and third["layer"]==3,"invalid third-layer generator")
    fourth = runpy.run_path(str(public/"fourth-generator/verify.py"))["verify"](G4)
    require(fourth["status"]=="EXACT_FOURTH_LAYER_GENERATOR_CHECKED" and fourth["layer"]==4,"invalid fourth-layer generator")
    full = set(product(range(9),range(3)))
    upper4 = {(i,j) for i,j in full if (3*i%9,0) in three}
    lower4 = {(3*i,j) for i,j in product(range(3),repeat=2)}
    require(upper4==lower4,"layer-4 exact lower and upper bounds differ")
    first = [{"P_power":i,"Q_power":j,"first_layer":next(n for n,S in enumerate([two,two,two,three,upper4,full]) if (i,j) in S)}
             for i,j in sorted(full)]
    histogram = dict(Counter(v["first_layer"] for v in first))
    require(histogram=={0:1,3:2,4:6,5:18},"unexpected first-layer distribution")
    return {"basis":["P","Q"],"orders":[9,3],"source_finite_descent_sha256":sha256(evidence).hexdigest(),
            "proof":"prior kernels and fourth-layer norm bound, then both P and Q principal at layer 5",
            "first_capitulation_counts":histogram,"each_base_class":first}


def main():
    if hasattr(sys,"set_int_max_str_digits"):
        sys.set_int_max_str_digits(0)
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--layer3",type=Path,required=True)
    parser.add_argument("--layer4",type=Path,required=True)
    parser.add_argument("--candidate",type=Path)
    parser.add_argument("--output",type=Path,required=True)
    parser.add_argument("--prior",type=Path,nargs=2,metavar=("PUBLIC_BUNDLE","DESCENT_RECEIPT"))
    args = parser.parse_args()
    f4,eta,result = preflight(args.layer3,args.layer4)
    out = {"status":"ETA_NORM_CHECKED","exit_code":0,"f":F,"preflight":result}
    if args.candidate:
        f5 = Real(5)
        G,digest = candidate(args.candidate,5,f5)
        eta5 = f5.lift(f4,eta)
        require(f5.norm(*G[:2])==f5.constant(-2*G[2]**2),"G does not have signed relative norm -2")
        require(add(scale(2,G[0]),f5.constant(G[2]))!=f5.constant(0),"G+1 unexpectedly preserves norm")
        progress("exact G norm and G+1 control checked")
        cube = f5.cube_using_norm(*G,-2)
        norm = trace_limit_from_eta(f5,cube,eta5)
        progress("exact third-power proof and conjugate denominator 8 checked")
        ninth = alpha_trace(f5.cube_using_norm(*cube,-8))
        progress("exact ninth-power proof and conjugate denominator 512 checked")
        out.update(status="EXACT_FIFTH_LAYER_GENERATOR_CHECKED",layer=5,degree=486,candidate_sha256=digest,
                   relative_norm_G=-2,candidate_denominator=G[2],
                   third_power=norm,ninth_power=ninth,G_plus_one_negative_control=True,
                   conclusion="G is an oriented generator of P in the fifth layer")
        if args.prior:
            out["complete_capitulation_profile"] = layers(*args.prior,args.layer3,args.layer4)
    out["checker_sha256"] = sha256(Path(__file__).read_bytes()).hexdigest()
    with args.output.open("x") as packet:
        json.dump(out,packet,indent=2,sort_keys=True);packet.write("\n")
    print(out["status"],flush=True)


if __name__=="__main__":
    main()
