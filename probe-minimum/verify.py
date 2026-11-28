#!/usr/bin/env python3
"""Replay fixed-3-torsion compression for the published three-prime batch."""

import argparse
from hashlib import sha256
from itertools import combinations, product
import json
from math import prod
from pathlib import Path
import runpy
import subprocess
import sys


HERE = Path(__file__).resolve().parent
DESCENT = HERE.parent/"finite-descent"
M,L = 729,243


def require(ok,message):
    if not ok:
        raise ValueError(message)


def dim(size):
    degree = next((i for i in range(4) if 3**i==size),None)
    require(degree is not None,"fixed-torsion set does not have vector-space size")
    return degree


def describe(probes,level,implementation):
    d,r = 3**level,len(probes)
    A,B,_ = implementation["system"](probes,level,M)
    reduction = implementation["Reduction"](A,B,M)
    require(len(A)==d*r and len(B)==d*r,"incomplete cyclic residue blocks")
    coeffs = [[u//L for u in B[i*d]] for i in range(r)]
    require(all(c in (0,1,2) for row in coeffs for c in row)
            and all(B[i*d+j]==B[i*d] for i in range(r) for j in range(d)),
            "right-hand side must be constant on each block and killed by 3")

    def fixed_member(v):
        target = [L*a for a in v for _ in range(d)]
        return all(sum(x*y for x,y in zip(row,target,strict=True))%s==0
                   for row,s in zip(reduction.U,reduction.divisors,strict=True))

    S_Y = {x for x in product(range(3),repeat=r) if fixed_member(x)}

    def rhs(a,b):
        return tuple((a*u+b*v)%3 for u,v in coeffs)

    D = {rhs(a,b) for a,b in product(range(3),repeat=2)}
    S_X = {tuple((a+b)%3 for a,b in zip(u,v,strict=True)) for u in S_Y for v in D}
    kernel = prod(reduction.kernel_factors())
    image_y,remainder = divmod(M**d,kernel)
    overlap = len(S_Y&D)
    require(not remainder and len(D)%overlap==0,"invalid subgroup index calculation")
    allowed = [(a,b) for a,b in product(range(3),repeat=2) if rhs(a,b) in S_Y]
    require(all(reduction.compatible((a,b))==((a,b) in allowed) for a,b in product(range(3),repeat=2)),
            "fixed-torsion intersections and full-system tests disagree")
    return {"primes":[p["p"] for p in probes],"S_Y":sorted(S_Y),"S_X":sorted(S_X),
            "dim_S_Y":dim(len(S_Y)),"dim_S_X":dim(len(S_X)),"D":sorted(D),"dim_D_intersect_Y":dim(overlap),
            "rhs_columns":list(zip(*coeffs)),"size_Y":image_y,"size_X":image_y*(len(D)//overlap),
            "kernel_factors":reduction.kernel_factors(),"affine_allowed_pairs":allowed}


def level_analysis(probes,n,implementation):
    full = describe(probes,n,implementation)
    cases = []
    for num in range(1,len(probes)+1):
        for indices in combinations(range(len(probes)),num):
            item = describe([probes[i] for i in indices],n,implementation)
            for kind in ("Y","X"):
                plane = full["S_"+kind]
                images = {tuple(v[i] for i in indices) for v in plane}
                injecting = len(images)==len(plane)
                require(injecting == (full["size_"+kind]==item["size_"+kind]),
                        "projection on fixed 3-torsion differs from projection on the full image")
                item["preserves_"+kind] = injecting
            cases.append(item)
    h = min(len(row["primes"]) for row in cases if row["preserves_Y"])
    a = min(len(row["primes"]) for row in cases if row["preserves_X"])
    expected = [(0,0)] if n==2 else [(0,0),(1,1),(2,2)]
    require(h==full["dim_S_Y"] and a==full["dim_S_X"] and full["affine_allowed_pairs"]==expected,
            "probe minima do not match direct affine and projection checks")
    return {"full":full,"all_nonempty_subsets":cases,"minimum_fixed_batch_homogeneous":h,
            "minimum_fixed_batch_augmented":a}


def main():
    if not __debug__:
        raise RuntimeError("run this verifier with Python assertions enabled")
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--gp",default="gp")
    ap.add_argument("--output",type=Path,required=True)
    args = ap.parse_args()
    out = args.output.resolve()
    out.mkdir(parents=True,exist_ok=True)
    require(not any(out.iterdir()),"choose a fresh output directory")
    inner = out/"finite-descent"
    command = [sys.executable,"-I","-B","-S",str(DESCENT/"verify.py"),"--output",str(inner),"--gp",args.gp]
    with (out/"finite-descent.stdout").open("wb") as log:
        subprocess.run(command,stdout=log,check=True,timeout=120)
    receipt = inner/"receipt.json"
    primed = json.loads(receipt.read_bytes())
    require(primed["status"]=="PORTABLE_FINITE_DESCENT_CHECKED" and primed["exit_code"]==0 and primed["modulus"]==M,
            "finite descent replay failed")
    rows = json.loads((inner/"prime-products.json").read_bytes())
    probes = rows[0]["rows"]
    require(primed["selected_primes"]==[27416857483,50917021039,58750408891]==[r["p"] for r in probes],
            "wrong published residue batch")
    implementation = runpy.run_path(str(DESCENT/"verify.py"))
    layers = {n:level_analysis(probes,n,implementation) for n in (2,3)}
    require(layers[2]["full"]["S_Y"]==[(0,0,0),(1,0,2),(2,0,1)] and
            layers[3]["full"]["S_Y"]==[v for v in product(range(3),repeat=3) if sum(v)%3==0] and
            all(x["full"]["dim_S_X"]==3 for x in layers.values()),"unexpected socle structure")
    result = {"status":"PORTABLE_PROBE_MINIMUM_CHECKED","exit_code":0,"modulus":M,
              "source_sha256":sha256(Path(__file__).read_bytes()).hexdigest(),
              "finite_descent_receipt_sha256":sha256(receipt.read_bytes()).hexdigest(),
              "primes":primed["selected_primes"],"layers":layers,
              "self_certifying_residue_minimum":3,
              "given_exponent_divides_243":{"minimum":2,"upper_bound":"Chebotarev existence",
                   "two_specific_primes":None}}
    path = out/"receipt.json"
    path.write_text(json.dumps(result,indent=2,sort_keys=True)+"\n")
    print(result["status"],flush=True)


if __name__=="__main__":
    main()
