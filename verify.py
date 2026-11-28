#!/usr/bin/env python3
"""Replay the finite arithmetic for the 3-tower at discriminant 895449."""

import argparse
from collections import Counter
import csv
from hashlib import sha256
from itertools import product
import json
from math import gcd, isqrt, lcm, prod
from pathlib import Path
import runpy
import subprocess


HERE = Path(__file__).resolve().parent
DATA = HERE/"data"
ALG = runpy.run_path(str(HERE/"algebra.py"))
Q, F, MOD = 298483, 895449, 3**9
ORDERS = (9,27,243)
ID = ((1,0,0),(0,1,0),(0,0,1))


def require(condition,message):
    if not condition:
        raise ValueError(message)


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def write_json(path,data):
    path.write_text(json.dumps(data,indent=2,sort_keys=True)+"\n")


def run(argv,label,out,payload=None,timeout=120):
    result = subprocess.run(list(map(str,argv)),input=payload,capture_output=True,check=False,timeout=timeout)
    (out/f"{label}.stdout").write_bytes(result.stdout)
    (out/f"{label}.stderr").write_bytes(result.stderr)
    require(result.returncode==0 and not result.stderr,f"execution failed: {label}; see output logs")
    return result.stdout.decode().splitlines()


def certified_prime(p):
    return p==2 or p>2 and p%2 and all(p%d for d in range(3,isqrt(p)+1,2))


def add(a,b,orders=ORDERS):
    return tuple((x+y)%n for x,y,n in zip(a,b,orders,strict=True))


def mul(k,v,orders=ORDERS):
    return tuple(k*x%n for x,n in zip(v,orders,strict=True))


def evaluate(columns,v,orders=ORDERS):
    return tuple(sum(x*y for x,y in zip(row,v,strict=True))%n for row,n in zip(zip(*columns),orders,strict=True))


def power(operator,k,orders=ORDERS):
    out = ID[:len(orders)]
    for _ in range(k):
        out = tuple(evaluate(operator,v,orders) for v in out)
    return out


def element_order(v,orders):
    return lcm(*(n//gcd(x,n) for x,n in zip(v,orders,strict=True)))


def profile(hist):
    order = sum(hist.values())
    torsion = [sum(n for a,n in hist.items() if a<=3**j) for j in range(6)]
    logs = []
    for n in torsion:
        r = 0
        while n%3==0:
            r += 1
            n //= 3
        require(n==1,"non-3-primary group size")
        logs.append(r)
    increments = [b-a for a,b in zip(logs,logs[1:])]+[0]
    require(logs[0]==0 and all(a>=b>=0 for a,b in zip(increments,increments[1:])),
            "inconsistent group filtration")
    factors = [3**j for j,(a,b) in enumerate(zip(increments,increments[1:]),1) for _ in range(a-b)]
    require(prod(factors)==order,"element counts do not reconstruct the group")
    return {"order":order,"invariant_factors":factors,"element_order_counts":dict(hist)}


def span(basis,orders=ORDERS):
    result = {(0,)*len(orders)}
    for v in basis:
        result = {add(a,mul(i,v,orders),orders) for a in result for i in range(element_order(v,orders))}
    return result


def kernel(operator,orders=ORDERS):
    return [x for x in product(*(range(n) for n in orders)) if evaluate(operator,x,orders)==x]


def matrix(columns):
    return "["+";".join(",".join(map(str,row)) for row in zip(*columns))+"]"


def classgroups(args,out,parameters):
    source = DATA/"low-layers.gp"
    archived = DATA/"low-layers.txt"
    references = parameters["provenance_sha256"]
    require(digest(source)==references["class_group_input"] and digest(archived)==references["class_group_output"],
            "frozen class-group fixture differs")
    lines = archived.read_text().splitlines()
    if args.rerun_classgroups:
        actual = run([args.gp,"-q","-f","-s","512M"],"classgroups",out,source.read_bytes(),timeout=1200)
        def essentials(data):
            return [line for line in data if line.startswith(("FIELD|","ACTION|","ORIENTATION|","VERIFIED|"))]
        require(essentials(actual)==essentials(lines),"recomputed low-layer field or oriented action differs")
        lines = actual
    groups,actions = {},{}
    for line in lines:
        fields = line.split("|")
        if fields[0]=="FIELD":
            name,discriminant,cyc,signature,count,polynomial = fields[1:]
            groups[name] = {"discriminant":int(discriminant),"invariant_factors":json.loads(cyc),
                            "signature":json.loads(signature),"order":int(count),"polynomial":polynomial}
        if fields[0]=="ACTION":
            actions[fields[1]] = json.loads(fields[2])
    require(any(line=="VERIFIED|895449|2" for line in lines) and
            groups["quadratic"]["invariant_factors"]==[9,3] and groups["sextic"]["invariant_factors"]==[27,9,3],
            "incomplete certified class-group input")
    return {"source_mode":"recomputed_bnfcertify" if args.rerun_classgroups else "frozen_certified_output",
            "fields":groups,"action_columns":actions}


def residue_rows(binary,seed,out):
    p,z,mu = (seed[k] for k in ("p","z","mu"))
    require(certified_prime(p) and (p-1)%(Q*MOD)==0,"invalid fully split prime")
    require(1<z<p and pow(z,Q,p)==1 and pow(mu,MOD,p)==1!=pow(mu,MOD//3,p),"bad primitive residues")
    x = pow(mu,MOD//243,p)
    require(pow(x,243,p)==1!=pow(x,81,p),"wrong high-layer cyclotomic root")
    lines = run([binary,p,x,z],f"split-{p}",out)
    tag,g = lines[0].split()
    gauss = int(g)
    require(tag=="GAUSS" and gauss*gauss%p==-Q%p,"invalid quadratic Gauss sum")
    logs = {pow(mu,i,p):i for i in range(MOD)}
    require(len(logs)==MOD,"residue logarithms do not cover the target cyclotomic group")
    row = []
    for i,line in enumerate(lines[1:]):
        j,r,plus,minus = map(int,line.split())
        require(i==j and r==pow(x,pow(4,i,243),p) and plus and minus and
                (r-1)*plus*minus%p==(pow(r,Q,p)-1)%p,"Legendre factor product fails")
        v = plus*pow(minus,-1,p)%p
        row.append(logs[pow(v,(p-1)//MOD,p)])
    require(len(row)==81 and pow(3,(Q-1)//2,Q)==Q-1,"wrong orbit or signed norm")
    third = [-sum(row[i::27])%MOD for i in range(27)]
    second = [-sum(third[i::9])%MOD for i in range(9)]
    return {"p":p,"x":x,"z":z,"mu":mu,"gauss":gauss,"discrete_logs":{"2":second,"3":third,"4":row}}


def integer_lattices(gp,rows,G,out):
    script = []
    for n in (2,3,4):
        dim = 3**n
        R = [entry["discrete_logs"][str(n)] for entry in rows]
        columns = [r[j:]+r[:j] for r in R for j in range(dim)]
        script.extend((f"H=mathnf(concat({matrix(columns)},{MOD}*matid({dim})));",
                       f'print("L{n}|",abs(matdet(H)),"|",matsnf(H));'))
        if n==4:
            diff = [-1]+[0]*26+[1]+[0]*53
            require(len(diff)==81,"wrong omega3 vector")
            script.append(f'print("omega3|",denominator(H^-1*{diff}~));')
    diagonal = [mul(n,v,(1000,)*3) for n,v in zip(ORDERS,ID,strict=True)]
    for n in range(4):
        g = power(G,3**n)
        images = [add(v,mul(-1,w)) for v,w in zip(g,ID,strict=True)]
        script.append(f'print("C{n}|",matsnf({matrix(diagonal+images)}));')
    text = ("default(nbthreads,1);\n"+"\n".join(script)+"\n").encode()
    (out/"lattices.gp").write_bytes(text)
    result = run([gp,"-q","-f","-s","256M"],"lattices",out,text)
    groups,cokernels = {},{}
    for line in result:
        tag,*fields = line.split("|")
        if tag.startswith("L"):
            order = int(fields[0])
            factor = sorted(abs(v) for v in json.loads(fields[1]) if abs(v)>1)
            require(prod(factor)==order and all(MOD%v==0 for v in factor),"bad lattice size")
            groups[tag[1:]] = {"invariant_factors":factor,"order":order}
        if tag=="omega3":
            require(fields==["1"],"X^27-1 is not in the fourth-layer lattice")
        if tag.startswith("C"):
            factors = sorted(abs(v) for v in json.loads(fields[0]) if abs(v)>1)
            cokernels[tag[1:]] = {"invariant_factors":factors,"order":prod(factors)}
    require(len(groups)==3 and len(cokernels)==4 and "omega3|1" in result,
            "incomplete integer lattice replay")
    require([groups[str(n)]["invariant_factors"] for n in (2,3,4)]==[[9,9,243],[9,27,243],[9,27,243]],
            "unexpected split arithmetic invariants")
    return groups,cokernels


def group_ring(rows,G):
    e = (0,0,1)
    T = lambda x:add(evaluate(G,x),mul(-1,x))
    te,t2 = T(e),T(T(e))
    basis = (e,te,t2)
    require(len(span(basis))==prod(ORDERS) and [element_order(v,ORDERS) for v in basis]==[243,27,9]
            and T(t2)==mul(-54,e), "local module does not have the advertised polynomial presentation")
    require(power(G,27)==ID,"bad third-layer Galois action period")
    powers = [e]
    for _ in range(26):
        powers.append(evaluate(G,powers[-1]))
    def relation(row):
        return all(sum(a*x[i] for a,x in zip(row,powers,strict=True))%ORDERS[i]==0 for i in range(3))
    require(all(relation(x["discrete_logs"]["3"]) for x in rows)
            and any(not relation(x["discrete_logs"]["3"][::-1]) for x in rows),"wrong group-ring orientation")
    return basis


def prove_root(binary,parameters,out):
    candidate = parameters["root_candidate"]
    order,vector = candidate["order"],candidate["vector"]
    require(order==243 and len(vector)==9,"wrong power witness")
    a,b,d = ALG["coordinates"](candidate)
    exact = ALG["exact_candidate"](a,b,d)
    require(exact["norm_tau_one"] and exact["integral"],"root candidate is not an integral norm-one unit")
    lines = run([binary,"logbounds"],"root-height",out)
    tag,version,scale = lines[0].split()
    require(tag=="MPFR" and int(scale)==20 and len(lines)==10,"malformed outward logarithms")
    bounds = []
    for i,line in enumerate(lines[1:]):
        j,exponent,lo,hi = map(int,line.split())
        require(i==j and exponent==pow(4,i,27) and lo<=hi,"wrong real embedding interval")
        bounds.append([lo,hi])
    logs = ALG["log_combination"](bounds,vector)
    trace = ALG["trace_bounds"](a,b,d,logs,order)
    require(trace is not None,"strict real trace inequality did not verify")
    perturbed = a.copy()
    perturbed[0] += d
    require(not ALG["exact_candidate"](perturbed,b,d)["norm_tau_one"],"incorrect root accepted by control")
    return {"order":order,"exponents":vector,"denominator":d,"algebra":exact,"trace":trace,
            "outward_logarithms":bounds,"logarithm_scale":2**20,"mpfr_version":version,
            "identity":"R^243=W^2; (W/R^121)^243=W","shifted_candidate_rejected":True}


def force_actual_module(root,G,basis,rows,low):
    w = [MOD//root["order"]*x%MOD for x in root["exponents"]*3]
    require(all(sum(x*y for x,y in zip(w,r[j:]+r[:j],strict=True))%MOD==0
                for row in rows for r in [row["discrete_logs"]["3"]] for j in range(27)),
            "certified root direction does not belong to the local radical")
    # Evaluate the orbit of the character on e, Te, T^2e. The relative sign is immaterial.
    forms = [(w[i],w[(i+1)%27]-w[i],w[(i+2)%27]-2*w[(i+1)%27]+w[i]) for i in range(27)]
    ann = [x for x in product(range(243),range(27),range(9))
           if all(sum(a*b for a,b in zip(x,v,strict=True))%MOD==0 for v in forms)]
    matrix_basis = [evaluate(basis,v) for v in ann]
    require(ann==[(0,0,0),(81,9,0),(162,18,0)] and
            set(matrix_basis)=={(0,0,0),(0,9,0),(0,18,0)},"wrong root orbit annihilator")
    quotient_orders = (9,9,243)
    require(evaluate(G,(0,9,0),quotient_orders)==(0,0,0),"line quotient is not invariant")
    points = kernel(G,quotient_orders)
    bad = profile(Counter(element_order(v,quotient_orders) for v in points))
    require(bad["invariant_factors"]==[27] and sorted(low["fields"]["quadratic"]["invariant_factors"])==[3,9],
            "the nonzero residual quotient was not ruled out")
    return {"annihilator_coordinates_e_Te_T2e":ann,"annihilator_original_basis":matrix_basis,
            "nonzero_option_ker_omega0":bad,"relative_unit_norm_sign":-1,"kernel_forced_zero":True}


def finite_tables(G,low,out):
    points = [(x,evaluate(G,x),element_order(x,ORDERS)) for x in product(*(range(n) for n in ORDERS))]
    layers = {}
    for n in range(4):
        op = power(G,3**n)
        elements = [x for x,_,_ in points if evaluate(op,x)==x]
        hist = Counter(element_order(v,ORDERS) for v in elements)
        layers[str(n)] = profile(hist)
    orders = [layers[str(n)]["invariant_factors"] for n in range(4)]
    require(orders==[[3,9],[3,9,27],[9,27,81],[9,27,243]],"wrong class-group layers")
    a1 = (27,9,3)
    sig = low["action_columns"]["sextic_sigma"]
    b = ((0,3,9),(0,3,0),(3,18,0))
    require(all(element_order(v,ORDERS)==n for v,n in zip(b,a1,strict=True)) and len(span(b))==729
            and all(evaluate(power(G,3),v)==v for v in b),"bad A1 dual basis")
    sig2 = [evaluate(sig,v,a1) for v in sig]
    require(all(sig2[j][i]*a1[j]%a1[i]==0 for i in range(3) for j in range(3)),
            "bad finite dual coordinates")
    dual = [[sig2[j][i]*a1[j]//a1[i]%a1[j] for j in range(3)] for i in range(3)]
    require(all(evaluate(G,v)==evaluate(b,col) for v,col in zip(b,dual,strict=True)),
            "A1 action differs")
    for field,n in (("quadratic",0),("sextic",1)):
        frozen = low["fields"][field]["invariant_factors"]
        tau = low["action_columns"][field+"_tau"]
        require(sorted(frozen)==layers[str(n)]["invariant_factors"] and
                all(tau[i][j]==((frozen[i]-1) if i==j else 0)
                    for i in range(len(tau)) for j in range(len(tau))),"incorrect lower-layer minus action")

    scalars = {}
    for j in range(81):
        s = pow(4,j,243)
        hist = Counter(order for (a,b_,c),(x,y,z),order in points
                       if (x-s*a)%9==0 and (y-s*b_)%27==0 and (z-s*c)%243==0)
        scalars[j] = profile(hist)
        expected = [3,27] if j%3==1 else [3,9]
        require(scalars[j]["invariant_factors"]==expected,"wrong scalar branch")
    path = out/"weights.csv"
    totals = Counter()
    with path.open("w",newline="") as target:
        writer = csv.writer(target,lineterminator="\n")
        writer.writerow(("j","gamma_scalar_mod_243","first_factor_order","second_factor_order","group_order"))
        for j in range(1,149240,2):
            p = scalars[j%81]
            writer.writerow((j,pow(4,j,243),*p["invariant_factors"],p["order"]))
            totals[j%3] += 1
    require(dict(totals)=={0:24873,1:24874,2:24873},"incorrect full host weight cover")
    return layers,{"row_count":sum(totals.values()),"j_mod3_counts":dict(totals),
                  "profiles_by_j_mod81":scalars,"csv":"weights.csv","csv_sha256":digest(path),
                  "dual_A1_generator_images":b}


def main(args):
    out = args.output.resolve()
    out.mkdir(parents=True,exist_ok=True)
    require(not any(out.iterdir()),"choose a fresh output directory")
    p = json.loads((DATA/"parameters.json").read_text())
    companion = p["host_companion"]
    require((p["q"],p["f"],p["split_precision"])==(Q,F,9) and certified_prime(Q) and Q%8==3 and
            certified_prime(companion) and companion%16==7 and 2*149239+3<min(Q,companion)<=2*149241+3,
            "wrong arithmetic or host domain")
    require(tuple(p["local_U3_basis_orders"])==ORDERS,"unexpected group presentation")
    G = tuple(map(tuple,p["gamma_columns"]))
    binary = out/"embeddings"
    command = [args.cc,"-std=c17","-O2","-Wall","-Wextra","-Werror"]
    for folder in args.include:
        command.extend(("-I",folder))
    command.extend((HERE/"embeddings.c","-o",binary,args.mpfr_lib))
    run(command,"compile",out)
    low = classgroups(args,out,p)
    rows = [residue_rows(binary,x,out) for x in p["split_prime_inputs"]]
    require(len({a["p"] for a in rows})==len(rows)==3,"expected three independent prime rows")
    write_json(out/"split-rows.json",rows)
    local,cokernels = integer_lattices(args.gp,rows,G,out)
    basis = group_ring(rows,G)
    root = prove_root(binary,p,out)
    rigidity = force_actual_module(root,G,basis,rows,low)
    layers,weights = finite_tables(G,low,out)
    require(all(layers[n]["order"]==cokernels[n]["order"] for n in layers)
            and cokernels["2"]["invariant_factors"]==local["2"]["invariant_factors"],
            "finite layer kernel and coinvariant order disagree")
    require(layers["2"]["order"]<layers["3"]["order"],"third layer is not the first stable layer")
    result = {"status":"PORTABLE_CERTIFICATE_CHECKED","exit_code":0,"f":F,"ell":3,"class_groups":layers,
              "C_coinvariants":cokernels,"root":root,"rigidity":rigidity,"low_layer_certificate":low,
              "stability":{"first_layer":3,"omega3_zero_on_fourth_local_quotient":True,
                           "maximum_local_exponent":243,"truncation":MOD},
              "ideal":{"relations":["243","27*T","9*T^2","T^3+54"],"T":"gamma-1","gamma":"zeta -> zeta^4",
                       "basis_e_Te_T2e":basis,"raw_gamma_columns":G,"group_order":59049},
              "local":local,"weights":weights,
              "source_sha256":{str(x.relative_to(HERE)):digest(x) for x in
                  [HERE/"verify.py",HERE/"algebra.py",HERE/"embeddings.c",*sorted(DATA.iterdir())]},
              "artifacts":{x.name:digest(x) for x in sorted(out.iterdir()) if x.is_file() and x.name!="embeddings"}}
    write_json(out/"receipt.json",result)
    print(json.dumps({"status":result["status"],"exit_code":0,"receipt_sha256":digest(out/"receipt.json")},sort_keys=True))


if __name__=="__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--output",type=Path,required=True)
    ap.add_argument("--gp",default="gp")
    ap.add_argument("--cc",default="cc")
    ap.add_argument("--include",action="append",type=Path,default=[])
    ap.add_argument("--mpfr-lib",default="-lmpfr")
    ap.add_argument("--rerun-classgroups",action="store_true")
    main(ap.parse_args())
