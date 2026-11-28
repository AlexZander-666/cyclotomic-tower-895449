#!/usr/bin/env python3
"""Certify the fourth-layer generator of the named sextic nine-class."""

import argparse
from fractions import Fraction as Rat
from hashlib import sha256
from itertools import product
import json
from math import gcd,isqrt,lcm
from pathlib import Path
import runpy
import subprocess
import sys

HERE = Path(__file__).resolve().parent
BASE = HERE.parent
PRIOR = BASE/"sextic-generator/verify.py"
RING = BASE/"fifth-generator/verify.py"
TRACE = BASE/"data/low-layers.txt"
F = 895449
ORDERS = (27,9,3)
CU = [1,-3,0,1]

OLD = runpy.run_path(str(PRIOR))
ARITH = runpy.run_path(str(RING))
add,scale = OLD["add"],OLD["scale"]
require = OLD["require"]


def digest(p):
    return sha256(Path(p).read_bytes()).hexdigest()


def check_hash(p,want):
    require(digest(p)==want,f"frozen input differs: {p}")


def mul_cubic(a,b):
    return OLD["multiply"](a,b,CU)


def pow_cubic(a,n):
    return OLD["power"](a,n,CU)


def cubic_inv(a):
    return OLD["inverse_cubic"](a)


def unit(a):
    inv = cubic_inv(a)
    require(all(Rat(x).denominator==1 for x in a+inv) and mul_cubic(a,inv)==[1,0,0],"cubic expression is not an integral unit")
    return inv


def rationals(x):
    return [str(v) for v in x]


def fraction_vector(x):
    d = lcm(*(Rat(v).denominator for v in x))
    return [int(v*d) for v in x],d


def combine_pair(a,b):
    A,p = fraction_vector(a)
    B,q = fraction_vector(b)
    d = lcm(p,q)
    return scale(d//p,A),scale(d//q,B),d


def candidate(path,n):
    field = ARITH["Real"](n)
    data = json.loads(path.read_bytes())
    require((data["f"],data["layer"],data["degree"])==(F,n,2*field.d),"incorrect candidate field")
    require(list(map(int,data["field_polynomial_low_first"]))==field.polynomial,"wrong cyclotomic polynomial")
    d = int(data["denominator"])
    require(d>0,"wrong candidate denominator")
    A,B = ([int(y) for y in data[f"numerator_{x}"]] for x in ("a","b"))
    for name,v in (("a",A),("b",B)):
        require(len(v)==field.d,"wrong number of coordinates")
        if name in data:
            require([Rat(x) for x in data[name]]==[Rat(x,d) for x in v],"mismatch in the two coordinate representations")
    return field,(A,B,d)


def low_basis():
    basis,s,t,pol,H,_,powers = OLD["sextic_basis"](TRACE)
    pc = [[1,0,0,0,0,0],t,OLD["multiply"](t,t,pol)]
    pc += [OLD["multiply"](s,x,pol) for x in pc]
    change = [OLD["solve"](pc,b) for b in basis]
    def coordinates(v):
        out = [sum(Rat(a)*col[i] for a,col in zip(v,change,strict=True)) for i in range(6)]
        return out[:3],out[3:]
    return basis,s,t,pol,H,powers,coordinates


def residue(v,x,p):
    ans = 0
    for a in reversed(v):
        a = Rat(a)
        ans = (ans*x+a.numerator*pow(a.denominator,-1,p))%p
    return ans


def base_oriented_primes(basis,s,t,pol,H):
    v = OLD["solve"](basis,[0,1,0,0,0,0])
    require(all(x.denominator==1 for x in v),"primitive element is not integral")
    facts = []
    valuations = {}
    reversals = {}
    for slot,norm,weight in ((0,269,3),(1,33792587,1)):
        mat = [list(map(int,row.split(","))) for row in H[slot][1:-1].split(";")]
        require(mat[0][0]==norm and mat[1:]==[[int(a==b) for b in range(6)] for a in range(1,6)],"not a cyclic integral HNF quotient")
        remaining = norm
        factors = []
        for p in range(2,isqrt(norm)+1):
            if remaining%p==0:
                e = 0
                while remaining%p==0:
                    e += 1
                    remaining //= p
                factors.append((p,e))
        if remaining>1:
            factors.append((remaining,1))
        for p,e in factors:
            require(p>=3 and p%2 and all(p%d for d in range(3,isqrt(p)+1,2)) and (3*F)%p,
                    "not an unramified rational prime")
            m = p**e
            values = [1]+[-x%m for x in mat[0][1:]]
            x = sum(a.numerator*b for a,b in zip(v,values,strict=True))%m
            s0,t0 = residue(s,x,m),residue(t,x,m)
            y = (t0+s0)%m
            require(x%p!=y%p and x==(t0-s0)%m and residue(pol,x,m)==residue(pol,y,m)==0
                    and residue(s,y,m)==-s0%m and residue(t,y,m)==t0
                    and residue(CU,t0,m)==0 and [residue(b,x,m) for b in basis]==values,"wrong or repeated conjugate place")
            at = valuations.setdefault(p,{})
            at[x%p] = at.get(x%p,0)+weight*e
            rev = reversals.setdefault(p,{})
            require(x%p not in rev or rev[x%p]==y%p,"inconsistent tau orientation")
            require(y%p not in rev or rev[y%p]==x%p,"inconsistent tau orientation")
            rev[x%p],rev[y%p] = y%p,x%p
            facts.append({"prime":p,"prime_power":m,"ideal_slot":slot+1,"multiplicity_in_I":weight*e,
                          "x":x,"tau_x":y,"t":t0,"HNF":mat})
    gaps = {p:max(abs(valuations[p].get(x,0)-valuations[p].get(y,0)) for x,y in rev.items())
            for p,rev in reversals.items()}
    require(gaps=={269:1,467:1},"unexpected relative prime valuation gaps")
    return facts,valuations,gaps


def rho_and_theta(out,powers,coords,gp):
    source = BASE/"data/low-bridge.gp"
    text = source.read_text().removesuffix("quit(0);\n")
    require("quit(0)" not in text,"unexpected original bridge terminator")
    extra = f"""
RhoI=idealmul(N1.nf,idealpow(N1.nf,B[1],3),B[2]);
RhoOld=extend(idealmul(N0.nf,idealpow(N0.nf,A[1],3),A[2]));
RhoTarget=idealhnf(N1.nf,idealmul(N1.nf,idealpow(N1.nf,RhoI,3),RhoOld));
RhoFind=bnfisprincipal(N1,RhoTarget,3);
if(RhoFind[1]!=[0,0,0]~ || idealhnf(N1.nf,RhoFind[2])!=RhoTarget,error("rho ideal identity"));
RhoB1=nfbasistoalg(N1.nf,{powers[0]}~); RhoB2=nfbasistoalg(N1.nf,{powers[1]}~);
if(idealhnf(N1.nf,RhoB1)!=idealhnf(N1.nf,idealpow(N1.nf,B[1],27)) || idealhnf(N1.nf,RhoB2)!=idealhnf(N1.nf,idealpow(N1.nf,B[2],9)),error("basis principal powers"));
if(idealhnf(N1.nf,RhoB1*RhoB2)!=idealhnf(N1.nf,idealpow(N1.nf,RhoI,9)),error("I ninth power"));
print("RHO|",vector(6,i,Str(RhoFind[2][i])));
print("RHO_IDEAL_HNF|",RhoTarget);
ThetaQ=extend(A[2]);
ThetaR=idealhnf(N1.nf,idealmul(N1.nf,idealpow(N1.nf,B[1],9),idealpow(N1.nf,B[2],6)));
ThetaTarget=idealhnf(N1.nf,idealdiv(N1.nf,ThetaQ,ThetaR));
ThetaFind=bnfisprincipal(N1,ThetaTarget,3);
Theta=nfbasistoalg(N1.nf,ThetaFind[2]);
if(ThetaFind[1]!=[0,0,0]~ || idealhnf(N1.nf,Theta)!=ThetaTarget,error("theta orientation"));
ThetaTau=0;
for(i=1,6,my(a=Mod(nfgaloisconj(N1.nf)[i],Q)); if(subst(lift(S),x,a)==-S && subst(lift(Z),x,a)==Z,ThetaTau=lift(a)));
if(ThetaTau==0 || idealhnf(N1.nf,1/Theta)==ThetaTarget || idealhnf(N1.nf,subst(lift(Theta),x,ThetaTau))==ThetaTarget,error("theta direction control"));
RhoB3=nfbasistoalg(N1.nf,{powers[2]}~);
if(idealhnf(N1.nf,RhoB3)!=idealhnf(N1.nf,idealpow(N1.nf,B[3],3)),error("third power ideal"));
ThetaJ=idealmul(N1.nf,idealpow(N1.nf,B[1],18),B[3]);
ThetaH(a,b,c)=idealhnf(N1.nf,idealmul(N1.nf,idealpow(N1.nf,B[1],a),idealmul(N1.nf,idealpow(N1.nf,B[2],b),idealpow(N1.nf,B[3],c))));
ThetaRow(a,b,c)={{
    my(A1=3*a+9*b+18*c, A2=a+6*b, x1, x2, carry1, carry2, L, R, corrected);
    x1=A1%27; x2=A2%9; carry1=A1\\27; carry2=A2\\9;
    L=idealmul(N1.nf,idealpow(N1.nf,RhoI,a),idealmul(N1.nf,idealpow(N1.nf,ThetaQ,b),idealpow(N1.nf,ThetaJ,c)));
    R=Theta^b*RhoB1^carry1*RhoB2^carry2;
    corrected=idealhnf(N1.nf,idealdiv(N1.nf,L,idealhnf(N1.nf,R)));
    if(corrected!=ThetaH(x1,x2,c),error("standard ideal HNF"));
    print("ROW|",[x1,x2,c,a,b,c,b,carry1,carry2]);
}};
for(a=0,8,for(b=0,2,for(c=0,2,ThetaRow(a,b,c))));
print("THETA|",vector(6,i,Str(ThetaFind[2][i])));
print("THETA_HNF|",ThetaTarget);
print("RHO_AND_I_NINTH_HNF_CHECKED");
quit(0);
"""
    script = (text+extra).encode()
    inp = out/"rho.gp"
    inp.write_bytes(script)
    p = subprocess.run([gp,"-q","-f","-s","256M"],input=script,capture_output=True,check=False,timeout=90)
    stdout,stderr = out/"rho.stdout",out/"rho.stderr"
    stdout.write_bytes(p.stdout);stderr.write_bytes(p.stderr)
    lines = p.stdout.decode().splitlines()
    require(p.returncode==0 and not p.stderr and lines[-1]=="RHO_AND_I_NINTH_HNF_CHECKED","rho and I^9 low ideal-HNF check failed")
    root = list(map(Rat,json.loads(next(x[4:] for x in lines if x.startswith("RHO|")))))
    pair = coords(root)
    info = {"integral_basis_coordinates":rationals(root),"quadratic_pair_coordinates":rationals(pair[0]+pair[1]),
            "actual_HNF":next(x.split("|",1)[1] for x in lines if x.startswith("RHO_IDEAL_HNF|")),
            "basis_principal_powers_checked":True,"I_ninth_power_checked":True,
            "input_sha256":digest(inp),"actual_output_sha256":digest(stdout),"base_bridge_source_sha256":digest(source)}
    theta = list(map(Rat,json.loads(next(x[6:] for x in lines if x.startswith("THETA|")))))
    tc = coords(theta)
    actual_rows = [json.loads(x[4:]) for x in lines if x.startswith("ROW|")]
    require(len(actual_rows)==81,"not all standard ideal HNFs were checked")
    return pair,info,{"polynomial_coordinates":rationals(tc[0]+tc[1]),
                       "ideal_hnf":next(x[10:] for x in lines if x.startswith("THETA_HNF|")),
                       "reversed_and_conjugated_direction_rejected":True,"actual_corrected_HNF_rows":actual_rows}


def preflight(path,out,gp):
    raw = json.loads(path.read_bytes())
    basis,s,t,pol,H,powers,coords = low_basis()
    facts,valuations,gaps = base_oriented_primes(basis,s,t,pol,H)
    beta = OLD["signed_pair_product"](coords(powers[0]),coords(powers[1]),CU)
    Nbeta = OLD["signed_norm"](*beta,CU)
    kappa = list(map(Rat,raw["kappa"]))
    u = mul_cubic(Nbeta,cubic_inv(pow_cubic(kappa,9)))
    ui = unit(u)
    require(all(x.denominator==1 for x in kappa),"kappa is not integral")
    require(beta[0]+beta[1]==list(map(Rat,raw["beta"])) and Nbeta==list(map(Rat,raw["beta_norm"]))
            and u==list(map(Rat,raw["unit"])) and ui==list(map(Rat,raw["unit_inverse"])),"preparation disagrees with reconstructed beta and kappa")
    Gnorm = mul_cubic(kappa,u)
    raw_norm = pow_cubic(u,8)
    require(pow_cubic(Gnorm,9)==mul_cubic(Nbeta,raw_norm)
            and mul_cubic(raw_norm,pow_cubic(ui,8))==[1,0,0],"ninth-power normalization identity fails")
    rho,rho_info,theta = rho_and_theta(out,powers,coords,gp)
    rhoN = OLD["signed_norm"](*rho,CU)
    eta_norm_ratio = scale(40,mul_cubic(pow_cubic(Gnorm,3),cubic_inv(rhoN)))
    eta_inverted = unit(eta_norm_ratio)
    pre = {"preparation_sha256":digest(path),"cubic_trace_sha256":digest(TRACE),"previous_integer_verifier_sha256":digest(PRIOR),
           "beta":rationals(beta[0]+beta[1]),"kappa":rationals(kappa),"u":rationals(u),"u_inverse":rationals(ui),
           "relative_norm_G":rationals(Gnorm),"relative_norm_raw_ninth_quotient":rationals(raw_norm),
           "relative_norm_cubic_quotient":rationals(eta_norm_ratio),"relative_norm_cubic_quotient_inverse":rationals(eta_inverted),
           "prime_ideals":facts,"I_prime_valuations_by_root":valuations,"conjugate_valuation_gaps":gaps,"rho":rho_info,"I_tau_I":"(kappa) from N(beta)=kappa^9*u and no fractional ideal torsion"}
    return beta,Nbeta,ui,Gnorm,rho,rhoN,pre,theta


def embed(v,n4):
    e3 = ARITH["Real"](3)
    numerator,den = fraction_vector(OLD["embed"](v))
    lifted,_,den = n4.lift(e3,(numerator,[0]*27,den))
    return [Rat(x,den) for x in lifted]


def cube(field,Z,Nnum):
    a,b,d = Z
    v = scale(4*F,field.mul(b,b))
    return field.mul(a,add(v,Nnum)),field.mul(b,add(v,scale(3,Nnum))),d**3


def pair_times(field,Z,W):
    A,B,d = Z
    C,D,e = W
    return (add(field.mul(A,C),scale(F,field.mul(B,D))),
            add(field.mul(A,D),field.mul(B,C)),d*e)


def reciprocal_lower(pair,norm):
    inv = cubic_inv(norm)
    return mul_cubic(pair[0],inv),scale(-1,mul_cubic(pair[1],inv))


def trace_vectors(field,G,T):
    a,b,d = G
    c,e,f = T
    X = scale(2,field.mul(a,c))
    Y = scale(2*F,field.mul(b,e))
    return add(X,Y),add(X,scale(-1,Y)),d*f


def trace_summary(row,d):
    g = gcd(d,*row)
    return {"denominator":abs(d)//g,
            "coefficient_numerator_sha256":sha256(("\n".join(str(a//g) for a in row)+"\n").encode()).hexdigest()}


def exact(path,beta,Nbeta,uinv,Gnorm,rho,rhoN,pre):
    field,G = candidate(path,4)
    A,B,d = G
    norm = field.norm(A,B)
    allowed,r = fraction_vector(embed(Gnorm,field))
    require(scale(r,norm)==scale(d*d,allowed),"wrong relative norm kappa*u")
    require(add(scale(2*d,A),field.constant(d*d))!=field.constant(0),"G+1 norm unexpectedly agrees")
    G3 = cube(field,G,norm)
    low3,s = fraction_vector(embed(pow_cubic(Gnorm,3),field))
    require(G3[2]**2%s==0,"a cube denominator does not clear its norm")
    G9 = cube(field,G3,scale(G3[2]**2//s,low3))
    invb = reciprocal_lower(beta,Nbeta)
    R = combine_pair(*(embed(v,field) for v in invb))
    true,bad,den = trace_vectors(field,G9,R)
    u4,v = fraction_vector(embed(pow_cubic(uinv,4),field))
    true_summary,bad_summary = trace_summary(true,den),trace_summary(bad,den)
    new_true,new_bad = trace_summary(field.mul(true,u4),den*v),trace_summary(field.mul(bad,u4),den*v)
    target9 = (269*467)**9
    require(true_summary["denominator"]==new_true["denominator"]==1 and bad_summary["denominator"]==new_bad["denominator"]==target9,
            "ninth-power trace or its conjugation denominator is wrong")
    f3,H3 = candidate(BASE/"ideal-generator/candidate.json",3)
    require(f3.norm(*H3[:2])==f3.constant(40*H3[2]**2),"old H3 has wrong norm")
    invr = reciprocal_lower(rho,rhoN)
    quotient = pair_times(f3,H3,combine_pair(*(OLD["embed"](x) for x in invr)))
    eta_inv = field.lift(f3,quotient)
    p,q,h = trace_vectors(field,G3,eta_inv)
    positive,negative = trace_summary(p,h),trace_summary(q,h)
    require(positive["denominator"]==1 and negative["denominator"]==(269*467)**3,
            "cubic shortcut trace or its conjugation denominator is wrong")
    return {"relative_norm_G":rationals(Gnorm),"candidate_denominator":d,"G_plus_one_fails_norm":True,
            "ninth_power_raw":{"relative_norm":"u^8","trace":true_summary,"conjugate":bad_summary},
            "ninth_power_normalized":{"relative_norm":1,"trace":new_true,"conjugate":new_bad},
            "third_power_shortcut":{"eta":"rho/H3","relative_norm":pre["relative_norm_cubic_quotient"],
                                    "inverse_relative_norm":pre["relative_norm_cubic_quotient_inverse"],
                                    "trace":positive,"conjugate":negative,"H3_sha256":digest(BASE/"ideal-generator/candidate.json")},
            "ideal_conclusion":"G generates g1^3*g2 after extension to F4"}


def full_kernel(S3,theta):
    third = json.loads(S3.read_bytes())
    require(third["status"]=="PORTABLE_SEXTIC_THIRD_LAYER_GENERATOR_CHECKED" and third["exit_code"]==0
            and third["full_kernel"]["all_729_scope"] and not third["full_kernel"]["stable_class_group_order_used"],"no independent third-layer kernel")
    replay = runpy.run_path(str(BASE/"fourth-generator/verify.py"))["verify"](BASE/"fourth-generator/candidate.json")
    require(replay["status"]=="EXACT_FOURTH_LAYER_GENERATOR_CHECKED" and replay["exit_code"]==0,"no explicit layer-four Q generator")
    k3 = {tuple(x) for x in third["full_kernel"]["K3"]}
    all_three = set(product(*(range(x) for x in ORDERS)))
    upper = {x for x in all_three if tuple(3*a%m for a,m in zip(x,ORDERS,strict=True)) in k3}
    gens = ((3,1,0),(9,6,0),(18,0,1))
    rows = []
    for u in product(range(9),range(3),range(3)):
        exps = [sum(a*b for a,b in zip(u,v,strict=True)) for v in zip(*gens,strict=True)]
        std = tuple(v%m for v,m in zip(exps,ORDERS,strict=True))
        rows.append({"standard_class":std,"powers_I_Q_J":u,"raw_ideal_exponents":exps,
                     "divide_by_beta1_beta2_beta3_to_these_powers":[x//m for x,m in zip(exps,ORDERS,strict=True)],
                     "divide_by_theta_to_this_power":u[1]})
    require(len(upper)==81 and upper=={x["standard_class"] for x in rows},"norm upper bound and actual generator span disagree")
    require((3,1,0) not in k3,"the named class already capitulates in layer 3")
    have = {tuple(v[:3]):v[3:] for v in theta["actual_corrected_HNF_rows"]}
    require(len(have)==81,"standard ideal HNF rows do not form a complete table")
    for row in rows:
        derived = [*row["powers_I_Q_J"],row["divide_by_theta_to_this_power"],
                   *row["divide_by_beta1_beta2_beta3_to_these_powers"][:2]]
        require(have[row["standard_class"]]==derived,"standard ideal correction differs from the exact HNF")
    return {"scope_all_729":True,"fourth_kernel_order":81,"generators":gens,"K4":sorted(upper),"classes":rows,
            "lower_bound":"explicit fourth-layer I and Q and third-layer J",
            "upper_bound":"relative norm sends each class to its triple in the true third-layer kernel",
            "theta_and_representatives":theta,"standard_representative_formulas_require_theta_HNF":False,"prior_third_receipt_sha256":digest(S3),
            "prior_Q4_candidate_sha256":replay["candidate_sha256"],"new_I_first_layer":4,"minimum_generator_absolute_degree":162}


def main():
    if hasattr(sys,"set_int_max_str_digits"):
        sys.set_int_max_str_digits(0)
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output",type=Path,required=True)
    p.add_argument("--gp",default="gp")
    a = p.parse_args()
    out = a.output.resolve()
    out.mkdir(parents=True,exist_ok=True)
    require(not any(out.iterdir()),"choose a fresh output directory")
    preceding=out/"sextic-third"
    with (out/"sextic-third.stdout").open("wb") as log:
        subprocess.run([sys.executable,"-I","-B","-S",str(PRIOR),"--output",str(preceding),"--gp",a.gp],stdout=log,check=True,timeout=1500)
    *data,pre,theta = preflight(HERE/"cubic-norm.json",out,a.gp)
    whole=full_kernel(preceding/"receipt.json",theta)
    checks=exact(HERE/"candidate.json",*data,pre)
    csv = "x,y,z,a_I,b_Q,c_J,divide_theta,divide_beta1,divide_beta2\n"
    for row in sorted(whole["classes"],key=lambda r:r["standard_class"]):
        v = [*row["standard_class"],*row["powers_I_Q_J"],row["divide_by_theta_to_this_power"],
             *row["divide_by_beta1_beta2_beta3_to_these_powers"][:2]]
        csv += ",".join(map(str,v))+"\n"
    require(csv.encode()==(HERE/"representatives.csv").read_bytes(),"replayed 81-row table disagrees with the release")
    (out/"representatives.csv").write_text(csv)
    packet = {"status":"PORTABLE_SEXTIC_FOURTH_GENERATOR_CHECKED","exit_code":0,"f":F,"preflight":pre,
              "source_sha256":digest(Path(__file__)),"candidate_sha256":digest(HERE/"candidate.json"),
              "checks":checks,"kernel":whole,"table_sha256":digest(out/"representatives.csv")}
    with (out/"receipt.json").open("x") as stream:
        json.dump(packet,stream,indent=2,sort_keys=True);stream.write("\n")
    print(packet["status"],flush=True)


if __name__=="__main__":
    main()
