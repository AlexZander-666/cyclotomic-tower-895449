#!/usr/bin/env python3
"""Orient the sextic capitulation plane using two explicit split-prime batches."""

import argparse
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
LOW = ROOT/"data/low-layers.txt"
PROBE_DATA = ROOT/"uniform-probes/primes.json"
ORDERS, LINE = (27,9,3), (9,3,0)
F, Q = 895449, 298483
ALL = set(product(*(range(o) for o in ORDERS)))
TOWER = runpy.run_path(str(ROOT/"verify.py"))
UNIFORM = runpy.run_path(str(ROOT/"uniform-probes/verify.py"))
DENSITY = runpy.run_path(str(ROOT/"probe-density/verify.py"))


def require(ok,msg):
    if not ok:
        raise ValueError(msg)


def capture_low():
    raw = LOW.read_text().splitlines()
    require("VERIFIED|895449|2" in raw,"low field transcript not certified")
    def select(prefix):
        return [line[len(prefix):].split("|") for line in raw if line.startswith(prefix)]
    field = select("FIELD|sextic|")
    require(len(field)==1 and json.loads(field[0][1])==list(ORDERS) and field[0][3]=="729","unexpected sextic group")
    order = [r for _,r,_,_ in select("ORDER|sextic|")]
    require(list(map(int,order))==list(ORDERS),"basis orders have changed")
    cyc = [Fraction(v) for v in json.loads(select("EMBEDDING_COEFFS|t|")[0][0])]
    rad = [Fraction(v) for v in json.loads(select("EMBEDDING_COEFFS|sqrt_f|")[0][0])]
    require([a-b for a,b in zip(cyc,rad,strict=True)]==[0,1,0,0,0,0],"primitive generator should be t-s")
    require(json.loads(select("ACTION|sextic_sigma|")[0][0])==[[1,6,2],[9,1,0],[9,3,1]]
            and json.loads(select("ACTION|sextic_tau|")[0][0])==[[26,0,0],[0,8,0],[0,0,2]],"sextic actions differ")
    polynomial = [int(v) for v in json.loads(select("POLYNOMIAL_COEFFS|sextic|")[0][0])]
    basis = [[Fraction(v) for v in row] for row in json.loads(select("INTEGRAL_BASIS|sextic|")[0][0])]
    generators = [row[1] for row in select("GENERATOR|sextic|")]
    orders = [(int(o),list(map(int,json.loads(a))),hnf) for _,o,a,hnf in select("ORDER|sextic|")]
    return polynomial,basis,rad,cyc,generators,orders


def gp_poly(coeffs):
    return "Polrev(["+",".join(map(str,coeffs))+"])"


def check_named_powers(gp_bin,premise,out):
    polynomial,basis,_,_,generators,orders = premise
    gp = ["default(nbthreads,1);",f"N=nfinit({gp_poly(polynomial)});",
          "B=["+",".join(gp_poly(v) for v in basis)+"];",
          'if(N.zk!=B,error("basis mismatch"));']
    for i,(G,(m,a,H)) in enumerate(zip(generators,orders,strict=True),1):
        gp.extend((f"G={G}; H={H}; a=nfbasistoalg(N,{a}~);",
                   f'if(idealpow(N,G,{m})!=H || idealhnf(N,a)!=H,error("bad named principal power {i}"));',
                   f'print("POWER|{i}|{m}|",abs(idealnorm(N,G)));'))
    gp.append("quit(0);")
    payload = ("\n".join(gp)+"\n").encode()
    (out/"sextic-powers.gp").write_bytes(payload)
    lines = TOWER["run"]([gp_bin,"-q","-f","-s","128M"],"sextic-powers",out,payload)
    require(len(lines)==3 and all(line.startswith(f"POWER|{i}|{m}|") for i,(line,m) in enumerate(zip(lines,ORDERS,strict=True),1)),
            "HNF script did not validate all three ideal powers")
    return lines


def residue(coeffs,x,p):
    ans = 0
    for c in reversed(coeffs):
        ans = (ans*x+c.numerator*pow(c.denominator,-1,p))%p
    return ans


def right_row(row,seed,h,premise):
    polynomial,basis,rad,cyc,_,orders = premise
    p,s,mu = (row[q] for q in ("p","sqrt_f","mu"))
    x = seed["x"]
    M = 3**h
    lookup = {pow(mu,i,p):i for i in range(M)}
    values = []
    for shift in range(3):
        e = pow(x,27*pow(4,shift,9),p)
        t = (e+pow(e,-1,p))%p
        a,b = (t-s)%p,(t+s)%p
        require((t**3-3*t+1)%p==0 and all(residue(polynomial,y,p)==0 for y in (a,b)),"invalid sextic field embedding")
        require(residue(rad,a,p)==s and residue(rad,b,p)==-s%p and residue(cyc,a,p)==residue(cyc,b,p)==t,
                "wrong oriented primitive element or conjugation")
        require(residue(rad,(t+s)%p,p)!=s,"wrong quadratic orientation passed the embedding test")
        basis_a = [residue(v,a,p) for v in basis]
        basis_b = [residue(v,b,p) for v in basis]
        vals = []
        for m,v,_ in orders:
            alpha,alpha_tau = (sum(c*x for c,x in zip(v,u,strict=True))%p for u in (basis_a,basis_b))
            require(alpha and alpha_tau,"zero residue for a named principal power")
            delta = alpha*pow(alpha_tau,-1,p)%p
            ell = lookup[pow(delta,(p-1)//M,p)]
            vals.append({"alpha":alpha,"alpha_tau":alpha_tau,"delta":delta,"residue_log":ell,"rhs":M//m*ell%M})
        values.append({"shift":shift,"t":t,"x":a,"x_tau":b,"principal_powers":vals})
    require(len({row["t"] for row in values})==3,"shift does not cycle through all three cubic roots")
    return values


def local_kernels(gp_bin,rows,h,out):
    M = 3**h
    script = ["default(nbthreads,1);"]
    for n in (2,3,4):
        d = 3**n
        A, B, Bbad = [],[],[]
        for row in rows:
            logs = row["unit_logs"][n]
            shifts = row["sextic_embeddings"]
            for i in range(d):
                A.append(logs[i:]+logs[:i])
                B.append([x["rhs"] for x in shifts[i%3]["principal_powers"]])
                Bbad.append([x["rhs"] for x in shifts[-i%3]["principal_powers"]])
        def matrix(x):
            return UNIFORM["gp_matrix"](x)
        script.extend((f'A={matrix(A)}; B={matrix(B)}; C={matrix(Bbad)};',
                       f'H=mathnf(concat(A,{M}*matid({3*d})));',
                       f'V=27*(H^-1*B); W=27*(H^-1*C);',
                       'if(denominator(V)!=1 || denominator(W)!=1,error("unexpected denominator"));',
                       f'print("ROWS|{n}|",vector({3*d},i,vector(3,j,V[i,j]%27)));',
                       f'print("WRONG|{n}|",vector({3*d},i,vector(3,j,W[i,j]%27)));'))
    script.append("quit(0);")
    gp_input = ("\n".join(script)+"\n").encode()
    (out/f"oriented-h{h}.gp").write_bytes(gp_input)
    lines = TOWER["run"]([gp_bin,"-q","-f","-s","384M"],f"oriented-h{h}",out,gp_input)
    layers = {n:{} for n in (2,3,4)}
    for line in lines:
        tag,n,raw = line.split("|")
        constraints = sorted(set(tuple(row) for row in json.loads(raw)))
        accepted = sorted(x for x in ALL if all(sum(a*b for a,b in zip(x,r,strict=True))%27==0 for r in constraints))
        layers[int(n)]["good" if tag=="ROWS" else "reversed_gamma_rhs"] = {"constraints":constraints,"accepted":accepted}
    return layers


def add(k,v,w):
    return tuple((k*x+y)%o for x,y,o in zip(v,w,ORDERS,strict=True))


def triple(v):
    return tuple(3*x%o for x,o in zip(v,ORDERS,strict=True))


def classify(batch,transfer):
    raw = json.loads(transfer.read_bytes())
    require(raw["status"]=="CAPITULATION_AND_NAMED_LINE_CHECKED" and raw["exit_code"]==0,
            "the norm and transfer certificate has not replayed")
    table = {r["m"]:r["kernel"] for r in raw["rows"] if r["i"]==1 and r["m"]<=6}
    require({m:x["order"] for m,x in table.items()}=={1:1,2:1,3:9,4:81,5:243,6:729},"incorrect certified filtration sizes")
    require(table[5]["invariant_factors"]==[3,9,9],"incorrect certified exponent at stage 5")
    possible = [{add(a,LINE,tuple(b*x for x in (9*k,0,1))) for a,b in product(range(3),repeat=2)} for k in range(3)]
    exact = []
    for h,entry in batch.items():
        layer = entry["layers"]
        k2,k3,k4 = (set(layer[n]["good"]["accepted"]) for n in (2,3,4))
        require(k2=={(0,0,0)} and len(k3)==9,"local congruences did not resolve the true plane")
        outcome = [i for i,S in enumerate(possible) if S==k3]
        require(outcome==[2],"wrong oriented plane")
        wrong = set(layer[3]["reversed_gamma_rhs"]["accepted"])
        require(wrong!=k3 and (18,0,1) not in wrong,"wrong cyclotomic direction was not distinguished")
        exact.append(k3)
        entry["classification"] = {"plane_k":outcome[0],"passed_plane_representatives":[x for x in range(3) if (9*x,0,1) in k3],
                 "wrong_shift_same_kernel":wrong==k3,"wrong_shift_accepted_plane_representatives":[x for x in range(3) if (9*x,0,1) in wrong]}
        scaled = {x for x in ALL if triple(x) in k3}
        require(len(scaled)==81 and all(triple(triple(x))==(0,0,0) for x in scaled),"bad fourth-layer norm preimage")
        require(scaled == k4,"fourth-layer congruences disagree with the known true kernel")
        entry["classification"]["local_fourth_exact"] = scaled==k4
    require(all(k==exact[0] for k in exact),"independent batches select different planes")
    zero = {(0,0,0)}
    K = {1:zero,2:zero,3:exact[0],4:{x for x in ALL if triple(x) in exact[0]},
         5:{x for x in ALL if triple(triple(x))==(0,0,0)},6:ALL}
    sizes = {n:len(X) for n,X in K.items()}
    require(sizes=={m:x["order"] for m,x in table.items()},"wrong exact kernel sizes")
    first = {x:next(n for n,v in K.items() if x in v) for x in sorted(ALL)}
    counts = dict(Counter(first.values()))
    require(counts=={1:1,3:8,4:72,5:162,6:486},"wrong first-capitulation counts")
    return {"kernel_sizes":sizes,"K3":sorted(K[3]),"K4":sorted(K[4]),"K5":sorted(K[5]),
            "first_counts":counts,"classes":[[*x,n] for x,n in first.items()]}


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--output",type=Path,required=True)
    cli.add_argument("--gp",default="gp")
    cli.add_argument("--cc",default="cc")
    cli.add_argument("--include",action="append",default=[])
    cli.add_argument("--mpfr-lib",default="-lmpfr")
    cli.add_argument("--rerun-classgroups",action="store_true")
    args = cli.parse_args()
    out = args.output.resolve()
    out.mkdir(parents=True,exist_ok=True)
    require(not any(out.iterdir()),"fresh output directory required")
    options = ["--gp",args.gp,"--cc",args.cc,"--mpfr-lib",args.mpfr_lib]
    for path in args.include:
        options.extend(("--include",path))
    if args.rerun_classgroups:
        options.append("--rerun-classgroups")
    prior = DENSITY["replay"]("capitulation.py","capitulation",out,options)
    binary = prior/"tower/embeddings"
    premise = capture_low()
    named = check_named_powers(args.gp,premise,out)
    batches = json.loads(PROBE_DATA.read_bytes())
    results = {}
    seen = set()
    for batch in batches:
        h = batch["source_precision"]
        require(h in (8,9) and h not in results,"wrong batch precision")
        rows = []
        for seed in batch["primes"]:
            require(seed["p"] not in seen,"need distinct probes in each independent batch")
            seen.add(seed["p"])
            score = UNIFORM["split_row"](binary,seed,h,h,[],out)
            score["sextic_embeddings"] = right_row(score,seed,h,premise)
            rows.append(score)
        require(len(rows)==3,"incomplete batch")
        results[h] = {"prime_rows":rows,"layers":local_kernels(args.gp,rows,h,out),
                      "modulus":3**h,"M_over_orders":[3**h//j for j in ORDERS]}
    require(set(results)=={8,9},"need both fully split batches")
    final = classify(results,prior/"receipt.json")
    csv = ("P1,P2,P3,first_layer\n"+"".join(",".join(map(str,x))+"\n" for x in final["classes"])).encode()
    require(csv==(HERE/"first-capitulation.csv").read_bytes(),"replayed table differs from the published coordinates")
    (out/"first-capitulation.csv").write_bytes(csv)
    packet = {"status":"PORTABLE_SEXTIC_FILTRATION_CHECKED","exit_code":0,"f":F,
              "source_sha256":sha256(Path(__file__).read_bytes()).hexdigest(),
              "source_low_transcript_sha256":TOWER["digest"](LOW),
              "transfer_receipt_sha256":TOWER["digest"](prior/"receipt.json"),
              "prime_source_sha256":TOWER["digest"](PROBE_DATA),"table_sha256":sha256(csv).hexdigest(),
              "principal_power_ideal_HNF":named,"batches":results,"filtration":final}
    TOWER["write_json"](out/"receipt.json",packet)
    print(packet["status"],flush=True)


if __name__=="__main__":
    main()
