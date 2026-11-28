#!/usr/bin/env python3
"""Verify the specified sextic ideal's third-layer principal generator exactly."""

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

F = 895449
ORDERS = (27,9,3)
CUBIC = [1,-3,0,1]
ORIGINAL_TRACE = "96052910d644349435f99df3e01b3a5da63e2603d00257cf44cd093f7046bfe1"


def require(ok,message):
    if not ok:
        raise ValueError(message)


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def json_data(path):
    return json.loads(path.read_bytes())


def add(a,b):
    return [x+y for x,y in zip(a,b,strict=True)]


def scale(s,a):
    return [s*x for x in a]


def convolution(a,b):
    output = [0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            output[i+j] += x*y
    return output


def multiply(a,b,modulus):
    d = len(modulus)-1
    v = convolution(a,b)
    for i in range(len(v)-1,d-1,-1):
        x = v[i]
        if x:
            for j,c in enumerate(modulus[:-1]):
                if c:
                    v[i-d+j] -= x*c
    return v[:d]+[0]*max(0,d-len(v))


def power(v,m,pol):
    answer = [1]+[0]*(len(pol)-2)
    while m:
        if m%2:
            answer = multiply(answer,v,pol)
        m //= 2
        if m:
            v = multiply(v,v,pol)
    return answer


def solve(columns,target):
    n = len(target)
    rows = [list(map(Rat,line))+[Rat(b)] for line,b in zip(zip(*columns,strict=True),target,strict=True)]
    for j in range(n):
        i = next(i for i in range(j,n) if rows[i][j])
        rows[j],rows[i] = rows[i],rows[j]
        rows[j] = [v/rows[j][j] for v in rows[j]]
        for k in range(n):
            if k!=j and rows[k][j]:
                rows[k] = add(rows[k],scale(-rows[k][j],rows[j]))
    return [r[-1] for r in rows]


def inverse_cubic(a):
    eye = [[int(i==j) for i in range(3)] for j in range(3)]
    return solve([multiply(a,e,CUBIC) for e in eye],eye[0])


def third_polynomial():
    curve = [0,1]
    for _ in range(3):
        new = convolution(convolution(curve,curve),curve)
        for i,x in enumerate(curve):
            new[i] -= 3*x
        curve = new
    curve[0] += 1
    return curve


def embed(v):
    # t1=S_9(t3)=S_3(S_3(t3)), each quadratic coordinate has degree <=18.
    S3 = [0,-3,0,1]
    S9 = convolution(convolution(S3,S3),S3)
    for i,x in enumerate(S3):
        S9[i] -= 3*x
    ans = [0]*27
    for i,col in enumerate(([1],S9,convolution(S9,S9))):
        for k,x in enumerate(col):
            ans[k] += x*v[i]
    return ans


def signed_pair_product(x,y,polynomial):
    a,b = x
    c,d = y
    mul = lambda l,r:multiply(l,r,polynomial)
    return add(mul(a,c),scale(F,mul(b,d))),add(mul(a,d),mul(b,c))


def signed_norm(a,b,polynomial):
    return add(multiply(a,a,polynomial),scale(-F,multiply(b,b,polynomial)))


def sextic_basis(trace):
    require(digest(trace)==ORIGINAL_TRACE,"original certified sextic BNF transcript digest changed")
    lines = trace.read_text().splitlines()
    require("VERIFIED|895449|2" in lines
            and "ACTION|sextic_tau|[[26, 0, 0], [0, 8, 0], [0, 0, 2]]" in lines,
            "missing canonical sextic certification or tau action")
    def select(prefix):
        return [r[len(prefix):].split("|") for r in lines if r.startswith(prefix)]
    field = select("FIELD|sextic|")[0]
    require(json.loads(field[1])==list(ORDERS) and int(field[3])==729,"wrong sextic class group")
    basis = [[Rat(v) for v in row] for row in json.loads(select("INTEGRAL_BASIS|sextic|")[0][0])]
    t = list(map(Rat,json.loads(select("EMBEDDING_COEFFS|t|")[0][0])))
    s = list(map(Rat,json.loads(select("EMBEDDING_COEFFS|sqrt_f|")[0][0])))
    polynomial = [int(x) for x in json.loads(select("POLYNOMIAL_COEFFS|sextic|")[0][0])]
    require(add(t,scale(-1,s))==[0,1,0,0,0,0],"incorrect primitive element expression")
    H = [g[1] for g in select("GENERATOR|sextic|")]
    powers = [list(map(int,json.loads(a))) for _,_,a,_ in select("ORDER|sextic|")]
    pc = [[1,0,0,0,0,0],t,multiply(t,t,polynomial)]
    pc += [multiply(s,v,polynomial) for v in pc]
    decoded = [solve(pc,b) for b in basis]
    first,third = [[sum(a*v[j] for a,v in zip(powers[i],decoded,strict=True)) for j in range(6)] for i in (0,2)]
    b1,b3 = ((x[:3],x[3:]) for x in (first,third))
    beta = signed_pair_product(signed_pair_product(b1,b1,CUBIC),b3,CUBIC)
    return basis,s,t,polynomial,H,beta,powers


def oriented_primes(basis,s,t,pol,H):
    raw = solve(basis,[0,1,0,0,0,0])
    require(all(v.denominator==1 for v in raw),"primitive element has nonintegral coordinates")
    facts = []
    for slot,p,weight in ((0,269,18),(2,1621043,1)):
        matrix = [[int(v) for v in row.split(",")] for row in H[slot][1:-1].split(";")]
        require(p%2 and all(p%d for d in range(3,isqrt(p)+1,2)),"ideal norm is not prime")
        require(matrix[0][0]==p and matrix[1:]==[[int(i==j) for j in range(6)] for i in range(1,6)],"not a degree-one ideal HNF")
        z = sum(a.numerator*b for a,b in zip(raw,[1]+[-v%p for v in matrix[0][1:]],strict=True))%p
        def evaluate(v,x):
            return sum(c.numerator*pow(c.denominator,-1,p)*pow(x,i,p) for i,c in enumerate(map(Rat,v)))%p
        s0,t0 = evaluate(s,z),evaluate(t,z)
        tau = (t0+s0)%p
        require(z==(t0-s0)%p and s0*s0%p==F%p and evaluate(CUBIC,t0)==0,
                "wrong residue embedding or quadratic sign")
        require(evaluate(pol,z)==evaluate(pol,tau)==0 and evaluate(s,tau)==-s0%p and evaluate(t,tau)==t0 and z!=tau,
                "prime is not distinct from its quadratic conjugate")
        require(all(evaluate(v,z)==r for v,r in zip(basis,[1]+[-v%p for v in matrix[0][1:]],strict=True)),
                "the residue map disagrees with the frozen HNF")
        require((3*F)%p!=0,"a relevant prime is ramified in the tower")
        facts.append({"prime":p,"ideal_slot":slot+1,"J_multiplicity":weight,"residue_degree":1,
                      "x":z,"tau_x":tau,"t":t0,"sqrt_f":s0,"HNF":matrix})
    expected = facts[0]["prime"]**54*facts[1]["prime"]**3
    return facts,expected


def preflight(trace,data):
    raw = json_data(data)
    basis,s,t,pol,H,beta,_ = sextic_basis(trace)
    primes,denominator = oriented_primes(basis,s,t,pol,H)
    require(list(map(Rat,raw["beta"]))==beta[0]+beta[1],"beta derived from the original BNF basis differs")
    require([[p["prime"],p["t"]] for p in primes]==raw["prime_roots"],"cubic norm-prime branches differ")
    beta_norm = signed_norm(*beta,CUBIC)
    kappa = list(map(Rat,raw["kappa"]))
    require(all(v.denominator==1 for v in kappa),"kappa is not integral")
    u = multiply(beta_norm,inverse_cubic(power(kappa,3,CUBIC)),CUBIC)
    inv_u = inverse_cubic(u)
    require(all(v.denominator==1 for v in u+inv_u),"u or its inverse is not integral")
    require(list(map(Rat,raw["beta_norm"]))==beta_norm and list(map(Rat,raw["unit"]))==u
            and list(map(Rat,raw["unit_inverse"]))==inv_u,"raw cubic norm or unit coordinates differ")
    expected_G_norm = multiply(kappa,inv_u,CUBIC)
    raw_Z_norm = power(inv_u,4,CUBIC)
    require(power(expected_G_norm,3,CUBIC)==multiply(beta_norm,raw_Z_norm,CUBIC)
            and multiply(raw_Z_norm,power(u,4,CUBIC),CUBIC)==[1,0,0],"unit normalization does not square and cube compatibly")
    cert = {"sixth_basis_trace_sha256":digest(trace),"preparation_sha256":digest(data),"beta":[str(x) for x in beta[0]+beta[1]],
            "kappa":[str(v) for v in kappa],"beta_norm":[str(v) for v in beta_norm],
            "u":[str(v) for v in u],"u_inverse":[str(v) for v in inv_u],
            "G_expected_norm":[str(x) for x in expected_G_norm],"raw_Z_expected_norm":[str(x) for x in raw_Z_norm],
            "oriented_degree_one_prime_HNFs":primes,"predicted_conjugate_trace_denominator":denominator,
            "identities":["J^3=(beta) from the certified sextic powers","J*tau(J)=(kappa) by the integral unit ratio and torsion-free ideals",
                          "N(beta)=kappa^3*u","N(beta/u^2)=(kappa/u)^3"]}
    return beta,inverse_cubic(beta_norm),u,expected_G_norm,denominator,cert


def scaled(v):
    D = lcm(*(Rat(a).denominator for a in v))
    return [int(D*a) for a in v],D


def unit_trace(A,B,d,beta,inv_beta_norm,unit,expected_G_norm,wanted):
    p = third_polynomial()
    mul = lambda a,b:multiply(a,b,p)
    N = signed_norm(A,B,p)
    K,kd = scaled(embed(expected_G_norm))
    require(scale(kd,N)==scale(d*d,K),"G has incorrect normalized relative norm kappa/u")
    require(add(scale(2*d,A),[d*d]+[0]*26)!=[0]*27,"G+1 unexpectedly preserves norm")
    A2,B2 = mul(A,A),mul(B,B)
    G3a = mul(A,add(A2,scale(3*F,B2)))
    G3b = mul(B,add(scale(3,A2),scale(F,B2)))
    # Multiply G^3 by tau(beta)/N(beta), represented in the small cubic subfield.
    P,pden = scaled(embed(multiply(beta[0],inv_beta_norm,CUBIC)))
    Q,qden = scaled(embed(multiply(beta[1],inv_beta_norm,CUBIC)))
    W = lcm(pden,qden)
    first = scale(2*(W//pden),mul(G3a,P))
    second = scale(2*F*(W//qden),mul(G3b,Q))
    true,conjugate = add(first,scale(-1,second)),add(first,second)
    den = d**3*W
    norm_power = power(unit,2,CUBIC)
    U,u_den = scaled(embed(norm_power))
    def analyze(vec,mod):
        g = gcd(mod,*vec)
        return {"denominator":abs(mod)//g,"reduced_numerator_sha256":sha256(("\n".join(str(c//g) for c in vec)+"\n").encode()).hexdigest()}
    raw,right_wrong = analyze(true,den),analyze(conjugate,den)
    new,new_wrong = analyze(mul(true,U),den*u_den),analyze(mul(conjugate,U),den*u_den)
    require(raw["denominator"]==new["denominator"]==1,"third-power traces are not integral")
    require(right_wrong["denominator"]==new_wrong["denominator"]==wanted,"unexpected conjugate trace denominator")
    return {"G_norm":[str(x) for x in expected_G_norm],"G_plus_one_failed_norm":True,
            "original_Z":{"norm_unit_formula":"u^-4","trace":raw,"conjugate_control":right_wrong},
            "normalized_Z":{"norm":1,"trace":new,"conjugate_control":new_wrong},
            "ideal_conclusion":"(G)=g1^18*g3 extended to layer 3"}


def read_generator(path):
    raw = json_data(path)
    require((raw["f"],raw["layer"],raw["degree"])==(F,3,54),"incorrect candidate field")
    if "field_polynomial_low_first" in raw:
        require(list(map(int,raw["field_polynomial_low_first"]))==third_polynomial(),"wrong cyclotomic relation")
    d = int(raw["denominator"])
    out = []
    for name in ("a","b"):
        coords = [int(x) for x in raw["numerator_"+name]]
        require(len(coords)==27,"wrong coordinate vector length")
        if name in raw:
            require([Rat(x) for x in raw[name]]==[Rat(x,d) for x in coords],"coordinate representations disagree")
        out.append(coords)
    require(d>0,"invalid candidate denominator")
    return out[0],out[1],d



def sextic_symbols(row,basis,s,t,pol,powers):
    prime,x,mu,s0 = (row[k] for k in ("p","x2","mu","sqrt_f"))
    require(pow(x,27,prime)==1!=pow(x,9,prime)
            and pow(mu,729,prime)==1!=pow(mu,243,prime),"wrong split residue roots")
    require((prime-1)%(729*298483)==0 and s0*s0%prime==F%prime
            and s0==-row["gauss"]*(pow(x,9,prime)-pow(x,-9,prime))%prime,"wrong quadratic sign")
    def evaluate(v,x0):
        answer = 0
        for c in reversed(v):
            c = Rat(c)
            answer = (answer*x0+c.numerator*pow(c.denominator,-1,prime))%prime
        return answer
    rho = pow(x,3,prime)
    cyclic = {pow(mu,243*i,prime):i for i in range(3)}
    result = []
    for j in range(3):
        r = pow(4,j,9)
        t0 = (pow(rho,r,prime)+pow(rho,-r,prime))%prime
        a,b = (t0-s0)%prime,(t0+s0)%prime
        require(evaluate(CUBIC,t0)==0 and evaluate(pol,a)==evaluate(pol,b)==0
                and evaluate(s,a)==s0 and evaluate(s,b)==-s0%prime
                and evaluate(t,a)==evaluate(t,b)==t0,"invalid primitive sextic embeddings")
        B0,B1 = ([evaluate(v,y) for v in basis] for y in (a,b))
        symbols = []
        for alpha in powers:
            A,T = (sum(x*y for x,y in zip(alpha,coords,strict=True))%prime for coords in (B0,B1))
            require(A*T%prime!=0,"split-prime principal generator is zero")
            symbols.append(243*cyclic[pow(A*pow(T,-1,prime)%prime,(prime-1)//3,prime)])
        result.append(symbols)
    return result


def finite_bounds(package,trace,products,finite):
    basis,s,t,polynomial,_,_,powers = sextic_basis(trace)
    batch = next(x for x in json_data(products) if x["h"]==8)
    require(batch["modulus"]==3**8,"incorrect split-prime batch")
    rows = []
    for raw in batch["rows"]:
        row = dict(raw)
        row["mu"] = pow(row["mu"],9,row["p"])
        row["rhs"] = sextic_symbols(row,basis,s,t,polynomial,powers)
        require(all((sum(row["n3"][j::9])+row["n2"][j])%729==0 for j in range(9)),"signed adjacent norms differ")
        rows.append(row)
    require([x["p"] for x in rows]==[27416857483,50917021039,58750408891],"wrong fixed split primes")
    reduction = runpy.run_path(str(package/"finite-descent/verify.py"))["Reduction"]
    results = {}
    for n in (2,3):
        A,D = [],[]
        for row in rows:
            logs = [x%729 for x in row[f"n{n}"]]
            require(len(logs)==3**n,"wrong unit orbit")
            for j in range(len(logs)):
                A.append(logs[j:]+logs[:j])
                D.append(row["rhs"][j%3]+row["rhs"][0]+row["rhs"][-j%3])
        bins = []
        factors = None
        for mode in range(3):
            r = reduction(A,[x[mode*3:(mode+1)*3] for x in D],729)
            factors = r.kernel_factors()
            expected = [9,9,243] if n==2 else [9,27,243]
            require(factors==expected and factors==finite["layers"][str(n)]["homogeneous_kernel_factors"],
                    "finite unit exponent bound has changed")
            bins.append([(9*a,3*b,c) for a,b,c in product(range(3),repeat=3) if r.compatible((a,b,c))])
        results[n] = {"allowed":bins[0],"wrong_constant":bins[1],"wrong_direction":bins[2],
                      "modulus":729,"prime_rows":len(A),"unit_kernel_factors":factors}
    require(results[2]["allowed"]==[(0,0,0)] and len(results[2]["wrong_constant"])>1,
            "second-layer injectivity or its discriminating control failed")
    return results


def full_kernel(package,trace,out,gp):
    new = out/"finite-descent"
    with (out/"finite-descent.stdout").open("wb") as o:
        subprocess.run([sys.executable,"-I","-B","-S",str(package/"finite-descent/verify.py"),
                        "--output",str(new),"--gp",gp],stdout=o,check=True,timeout=1500)
    finite = json_data(new/"receipt.json")
    require(finite["status"]=="PORTABLE_FINITE_DESCENT_CHECKED" and finite["exit_code"]==0
            and finite["no_higher_class_group_or_stable_module_input"] is True,"finite descent did not replay")
    checked = finite_bounds(package,trace,new/"prime-products.json",finite)
    low = runpy.run_path(str(package/"sextic-filtration/verify.py"))
    powers = low["check_named_powers"](gp,low["capture_low"](),out)
    _,ext,_,_,bridge = runpy.run_path(str(package/"named_line.py"))["exact_bridge"](gp,out)
    require(ext==[(3,6,0),(9,6,0)],"wrong exact base-to-sextic extension")
    third = runpy.run_path(str(package/"ideal-generator/verify.py"))["verify"](package/"ideal-generator/candidate.json")
    require(third["status"]=="EXACT_PRINCIPAL_GENERATOR_CHECKED" and third["exit_code"]==0,
            "H3 principal-generator check failed")
    ell = tuple((3*x+y)%m for x,y,m in zip(*ext,ORDERS,strict=True))
    J = (18,0,1)
    K = sorted({tuple((a*x+b*y)%m for x,y,m in zip(ell,J,ORDERS,strict=True))
                for a,b in product(range(3),repeat=2)})
    require(ell==(18,6,0) and len(K)==9 and checked[3]["allowed"]==K,
            "two known principal ideals do not give the entire local upper bound")
    return {"K3":K,"positive_directions":[ell,J],"all_729_scope":True,"first_layer_for_J":3,
            "minimal_degree_of_generator":54,"stable_class_group_order_used":False,
            "norm_argument":"the second-layer kernel is trivial; the relative norm from layer three multiplies by 3",
            "verified_sextic_powers":powers,"finite_layers":checked,"exact_low_ideal_bridge":bridge,
            "H3_candidate_sha256":third["candidate_sha256"],"finite_descent_receipt_sha256":digest(new/"receipt.json")}


def main():
    if hasattr(sys,"set_int_max_str_digits"):
        sys.set_int_max_str_digits(0)
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output",type=Path,required=True)
    p.add_argument("--gp",default="gp")
    p.add_argument("--standalone",action="store_true",help="check the named generator using Python alone")
    args = p.parse_args()
    here = Path(__file__).resolve().parent
    package = here.parent
    trace,parameters,candidate = package/"data/low-layers.txt",here/"cubic-norm.json",here/"candidate.json"
    out = args.output.resolve()
    out.mkdir(parents=True,exist_ok=True)
    require(not any(out.iterdir()),"use a fresh output directory")
    beta,inv_norm,u,expected,wrong,proof = preflight(trace,parameters)
    A,B,d = read_generator(candidate)
    result = unit_trace(A,B,d,beta,inv_norm,u,expected,wrong)
    packet = {"status":"PORTABLE_SEXTIC_THIRD_LAYER_GENERATOR_CHECKED","exit_code":0,"f":F,
              "preflight":proof,"checks":result,"candidate_denominator":d,
              "source_sha256":digest(Path(__file__)),"candidate_sha256":digest(candidate)}
    if not args.standalone:
        packet["full_kernel"] = full_kernel(package,trace,out,args.gp)
    with (out/"receipt.json").open("x") as stream:
        json.dump(packet,stream,indent=2,sort_keys=True);stream.write("\n")
    print(packet["status"],flush=True)


if __name__=="__main__":
    main()
