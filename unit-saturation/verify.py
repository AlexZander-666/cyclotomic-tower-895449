#!/usr/bin/env python3
"""Replay exact unit roots, the two oriented orbits, and all norm quotients."""

import argparse
from fractions import Fraction
import gzip
from hashlib import sha256
from itertools import product
import json
from math import gcd, lcm, prod
from pathlib import Path
import runpy
import shlex
import subprocess
import sys

HERE = Path(__file__).resolve().parent
PACKAGE = HERE.parent
PERIOD = PACKAGE/"period-units"
DESCENT = PACKAGE/"finite-descent"
MOD = 729


def require(ok, message):
    if not ok:
        raise ValueError(message)


def sha(path):
    return sha256(path.read_bytes()).hexdigest()


def write(path, packet):
    with path.open("x") as handle:
        json.dump(packet,handle,sort_keys=True,indent=2)
        handle.write("\n")


def load_compact(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def reduce_x(terms):
    terms = list(terms)
    for i in range(27):
        terms[i] -= terms[i+54]
        terms[i+27] -= terms[i+54]
    return terms[:54]


def lift_polynomial(coefficients, step):
    terms = [0]*81
    for i,a in enumerate(coefficients):
        terms[step*i%81] += a
    return reduce_x(terms)


def evaluate_power_basis(coefficients, step):
    result = [0]*81
    for a in reversed(coefficients):
        result = [result[(i-step)%81]+result[(i+step)%81] for i in range(81)]
        result[0] += a
    return result


def convert(entry, layer):
    step = 3**(3-layer)
    blocks = [list(map(Fraction,entry[key])) for key in ("a","b")]
    require(all(len(block)==3**layer for block in blocks),"wrong real power basis")
    den = lcm(*(value.denominator for block in blocks for value in block))
    a,b = [evaluate_power_basis([int(den*x) for x in block],step) for block in blocks]
    # sqrt(895449) = -(2w-1)(X^27-X^-27) in both levels.
    s = [b[(i-27)%81]-b[(i+27)%81] for i in range(81)]
    return [den],reduce_x([x+y for x,y in zip(a,s,strict=True)]),reduce_x([-2*x for x in s])


def run(command, out, label):
    log,err=(out/f"{label}.{suffix}" for suffix in ("stdout","stderr"))
    with log.open("xb") as a,err.open("xb") as b:
        process=subprocess.run(list(map(str,command)),stdout=a,stderr=b,check=False,timeout=300)
    require(process.returncode==0,f"{label} failed; see {err}")
    return {"exit_code":0,"stdout_sha256":sha(log),"stderr_sha256":sha(err)}


def exact_powers(args,out,data):
    frozen=[PERIOD/"data"/f"n{i}.json.gz" for i in (0,2,3)]
    u0,u2,u3=map(load_compact,frozen)
    require([(u["n"],u["q"],u["quadratic_constant"],u["root_order"]) for u in (u0,u2,u3)]
            == [(0,298483,74621,3),(2,298483,74621,27),(3,298483,74621,81)],"wrong unit coordinates")
    rd,ra,rb=convert(data["R3"],3)
    td,ta,tb=convert(data["theta3"],3)
    od,oa,ob=convert(data["R2"],2)
    u2a,u2b=[lift_polynomial(u2["U"][key],3) for key in ("a","b")]
    inputs=(rd,u3["U"]["a"],u3["U"]["b"],u0["U"]["a"],u0["U"]["b"],ra,rb,td,ta,tb,u2a,u2b,
            od,oa,ob,data["v2"],data["v3"])
    payload=out/"coordinate-input.txt"
    with payload.open("x") as handle:
        for row in inputs:
            handle.write(" ".join(map(str,row))+"\n")
    binary=out/"check_unit"
    source=HERE/"check_unit.c"
    gauss=PERIOD/"gauss_ring.c"
    build=run([args.cc,"-std=c17","-O3","-Wall","-Wextra","-Werror",f'-DGAUSS_RING_SOURCE="{gauss}"',
               source,*shlex.split(args.flint_flags),"-o",binary],out,"compile")
    replay=run([binary,payload],out,"arithmetic")
    expected=["EXACT_OLD_R243_V2_AND_SIGNED_ADJACENT_NORM","EXACT_R27_V2_AND_THETA27_V",
              "RELATIVE_UNIT_NORM_AND_WRONG_ORIENTATION","SIGNED_GAMMA9_CUBE_AND_ABSOLUTE_DEGREE_54"]
    require((out/"arithmetic.stdout").read_text().splitlines()==expected,"ring replay statements differ")
    return {"build":build,"replay":replay,"payload_sha256":sha(payload),
            "exact_R2_power":243,"exact_R3_and_theta3_power":27,"theta3_degree":54,
            "norm_U3_to_U2":"U2 inverse","norm_R2_R3_theta3":1,"wrong_direction_controls_rejected":True,
            "relative_gamma9_cube":"original U0 inverse",
            "input_hashes":{p.name:sha(p) for p in [source,gauss,*frozen]}}


def add(a,b):
    return tuple((x+y)%MOD for x,y in zip(a,b,strict=True))


def scale(a,k):
    return tuple(k*x%MOD for x in a)


def shift(a,k):
    return a[-k:]+a[:-k] if k else a


def order(a):
    return MOD//gcd(MOD,*a)


def span(basis, sizes=None):
    pts={tuple([0]*len(basis[0]))}
    for i,g in enumerate(basis):
        k=1
        while scale(g,k) not in pts:
            k+=1
        if sizes is not None:
            require(k==sizes[i],"dependent diagonal kernel generators")
        old=len(pts)
        shifts=[scale(g,j) for j in range(k)]
        pts={add(point,offset) for point in pts for offset in shifts}
        require(len(pts)==old*k,"incorrect kernel transversal")
    return pts


def signed_include(v):
    return scale(v,-1)*3


def quotient_factors(group,image):
    previous = 1
    dimensions=[]
    for j in range(1,6):
        torsion = sum(scale(g,3**j) in image for g in group)//len(image)
        increment = torsion//previous
        rank = 0
        while increment>1:
            increment,r=divmod(increment,3)
            require(not r,"incorrect norm quotient torsion count")
            rank+=1
        dimensions.append(rank)
        previous=torsion
    dimensions.append(0)
    out=[3**(j+1) for j in range(5) for _ in range(dimensions[j]-dimensions[j+1])]
    require(prod(out)==len(group)//len(image),"incomplete norm quotient Smith factors")
    return out


def model_checks(out,data,tower):
    inp=DESCENT/"data/inputs.json"
    frozen=json.loads(inp.read_bytes())
    residue=runpy.run_path(str(DESCENT/"residues.py"))
    descent=runpy.run_path(str(DESCENT/"verify.py"))
    batches,factor_count=residue["process"](frozen["batches"],frozen["q"],frozen["f"],frozen["basis"])
    rows,=batches
    require(rows["h"]==8 and len(rows["rows"])==3,"wrong split-prime precision or coverage")
    prime_rows=rows["rows"]
    write(out/"recomputed-split-rows.json",prime_rows)
    groups=[]
    basis=[]
    types=[]
    for n in (2,3):
        matrix,rhs,_=descent["system"](prime_rows,n,MOD)
        reduced=descent["Reduction"](matrix,rhs,MOD)
        diagonal=reduced.divisors[:reduced.width]
        sizes=[divisor for divisor in diagonal if divisor>1]
        vectors=[scale(tuple(v),MOD//d) for d,v in zip(diagonal,reduced.V,strict=True) if d>1]
        require(all(order(v)==d and all(descent["dot"](r,v)%MOD==0 for r in matrix)
                    for d,v in zip(sizes,vectors,strict=True)),"reduced kernel basis is invalid")
        basis.append(vectors)
        groups.append(span(vectors,sizes))
        types.append(sizes)
    low,top=groups
    expected_tower=tower["C_coinvariants"]
    require(types==[[9,9,243],[9,27,243]]
            and [len(low),len(top)]==[expected_tower[str(n)]["order"] for n in (2,3)]
            and tower["stability"]["first_layer"]==3 and tower["stability"]["maximum_local_exponent"]==243,
            "original split kernels are not tied to the certified stable tower")
    eta=scale(tuple(data["v2"]),3)
    theta=scale(tuple(data["v3"]),27)
    require(order(eta)==243 and span([shift(eta,i) for i in range(9)])==low,"old exact root orbit does not generate")
    included={signed_include(g) for g in low}
    require(len(included)==19683 and included<=top and len(top)==59049,"signed inclusion differs")
    require(order(theta)==27 and theta in top-included and scale(theta,3) in included
            and add(shift(theta,9),scale(theta,-1))==(243,)*27,"wrong oriented new class")
    require({g for g in top if order(g)<=9}=={g for g in included if order(g)<=9},"nine-torsion minimum fails")
    cosets=[{add(g,scale(theta,i)) for g in included} for i in range(3)]
    require(set.union(*cosets)==top and all(len(c)==19683 for c in cosets),"two-orbit total differs")
    generators=basis[1]
    rad=[scale(g,3) for g in generators]+[add(shift(g,1),scale(g,-1)) for g in generators]
    require(len(top)//len(span(rad))==9,"wrong minimum orbit count")
    for g in top:
        raw_norm=tuple(-sum(g[j::9])%MOD for j in range(9))
        require(signed_include(raw_norm)==scale(g,3),"wrong norm fold")
    norm_quotients={}
    for gap in range(1,6):
        norm_set={scale(g,3**gap) for g in top}
        require(norm_set<=included,"relative norm does not land in W2")
        norm_quotients[str(gap+2)]=quotient_factors(included,norm_set)
    require(norm_quotients=={"3":[3,3],"4":[3,9,9],"5":[9,9,27],"6":[9,9,81],"7":[9,9,243]},
            "incorrect norm quotient factors")
    return {"prime_count":3,"replayed_original_factor_count":factor_count,"modulus":MOD,"types":types,
            "old_orbit_order":len(low),"two_orbit_order":len(top),"index":len(top)//len(low),
            "minimum_adjoining_order":27,"minimum_orbits":2,"fixed_n2_quotient_factors":norm_quotients,
            "same_factors_as_n7_at_all_later_layers":True,"stable_adjacent_factors":[3,3,3],
            "verified_norm_fold_count":len(top),"input_sha256":sha(inp)}


def main():
    if hasattr(sys,"set_int_max_str_digits"):
        sys.set_int_max_str_digits(0)
    require(__debug__,"enable assertions for the reused split-prime check")
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path,required=True)
    parser.add_argument("--gp",default="gp")
    parser.add_argument("--cc",default="cc")
    parser.add_argument("--flint-flags",default="-lflint -lgmp")
    parser.add_argument("--mpfr-include",action="append",default=[])
    parser.add_argument("--mpfr-lib",default="-lmpfr")
    args=parser.parse_args()
    out=args.output.resolve()
    out.mkdir(parents=True,exist_ok=True)
    require(not any(out.iterdir()),"choose a fresh output directory")
    p=HERE/"coordinates.json.gz"
    data=load_compact(p)
    require((data["q"],data["f"],len(data["v2"]),len(data["v3"]))==(298483,895449,9,27),"wrong fixed tower")
    arithmetic=exact_powers(args,out,data)
    old=out/"tower"
    cmd=[sys.executable,"-I","-B","-S",PACKAGE/"verify.py","--output",old,"--gp",args.gp,
         "--cc",args.cc,f"--mpfr-lib={args.mpfr_lib}"]
    for directory in args.mpfr_include:
        cmd.extend(("--include",directory))
    old_log=run(cmd,out,"tower")
    tower_path=old/"receipt.json"
    tower=json.loads(tower_path.read_bytes())
    require(tower["status"]=="PORTABLE_CERTIFICATE_CHECKED" and tower["exit_code"]==0,"previous tower replay failed")
    model=model_checks(out,data,tower)
    packet={"status":"PORTABLE_UNIT_SATURATION_CHECKED","exit_code":0,"field_discriminant":895449,
            "arithmetic":arithmetic,"finite_model":model,"tower_replay":old_log,
            "tower_receipt_sha256":sha(tower_path),"source_sha256":sha(Path(__file__)),
            "coordinates_sha256":sha(p)}
    write(out/"receipt.json",packet)
    print(packet["status"],flush=True)


if __name__=="__main__":
    main()
