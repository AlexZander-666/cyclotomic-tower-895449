#!/usr/bin/env python3
"""Replay the Kummer group orders and exact finite counts in the density theorem."""

import argparse
from fractions import Fraction
from hashlib import sha256
from itertools import product
import json
from math import comb, prod
from pathlib import Path
import subprocess
import sys


ROOT = Path(__file__).resolve().parents[1]
M = 729


def require(ok,message):
    if not ok:
        raise ValueError(message)


def digest(p):
    return sha256(p.read_bytes()).hexdigest()


def json_at(path):
    return json.loads(path.read_bytes())


def replay(script, name, output, options):
    target = output/name
    command = [sys.executable,"-I","-B","-S",str(ROOT/script),"--output",str(target),*options]
    with (output/f"{name}.stdout").open("wb") as log:
        subprocess.run(command,stdout=log,check=True,timeout=1500)
    return target


def exact_groups(tower,finite,primes):
    require(tower["status"]=="PORTABLE_CERTIFICATE_CHECKED" and tower["exit_code"]==0
            and tower["rigidity"]["kernel_forced_zero"] and tower["stability"]["first_layer"]==3,
            "the actual unit quotient has not been certified")
    require(finite["status"]=="PORTABLE_PROBE_MINIMUM_CHECKED" and finite["exit_code"]==0
            and finite["modulus"]==M,"the finite augmented image is unavailable")
    checked = 0
    for row in primes:
        p = row["p"]
        require(pow(row["x3"],3,p)==row["x2"] and pow(row["x3"],27,p)==pow(row["x2"],9,p)
                and (p-1)%(729*298483)==0,"the probe orientations are incompatible")
        for j,r in product(range(9),range(27)):
            require((sum(row["n3"][(r+j+9*i)%27] for i in range(3))+row["n2"][(r+j)%9])%M==0,
                    "the signed norm identity fails")
            checked += 1
    V = [list(v) for v in product(range(3),repeat=3)]
    layers = {}
    for n,d in ((2,9),(3,27)):
        units = tower["C_coinvariants"][str(n)]["invariant_factors"]
        model = finite["layers"][str(n)]["full"]
        require(units==model["kernel_factors"] and units=={2:[9,9,243],3:[9,27,243]}[n],
                "the residue kernel order differs from the exact unit quotient order")
        S = M**d//prod(units)
        relations = model["affine_allowed_pairs"]
        require(relations==([[0,0]] if n==2 else [[0,0],[1,1],[2,2]]),"wrong span of the base ratios modulo units")
        H = S*9//len(relations)
        e,g = {2:(45,47),3:(152,153)}[n]
        require(S==model["size_Y"]==3**e and H==model["size_X"]==3**g and model["S_X"]==V
                and model["dim_S_X"]==3,"the exact Kummer orders or fixed 3-torsion differ")
        layers[n] = {"S_order":S,"H_order":H,"log3_S_order":e,"log3_H_order":g,"unit_factors":units,
                     "delta_relation_space":relations,"faithful_augmented_image":True,"fixed_3_torsion_dimensions":3}
    return layers,{"dimension":3,"common_coordinates":V,
                   "common_via_norm_inclusion":True,"norm_compatibility_checks":checked}


def dvr():
    # For Y_3 in the two-prime experiment, the primitive cyclotomic factor annihilates Y_3.
    polynomial = [comb(18,i)+(comb(9,i) if i<=9 else 0)+int(i==0) for i in range(19)]
    require(polynomial[0]==3 and polynomial[-1]==1 and all(c%3==0 for c in polynomial[:-1]),
            "Phi_27(1+T) is not Eisenstein")
    return {"Phi27_of_one_plus_T_ascending":polynomial,"Eisenstein_at_3":True,
            "nonzero_cyclic_quotient_fixed_order":3}


def rank_fraction(columns,rows):
    count = [1]+[0]*columns
    for _ in range(rows):
        after = [0]*(columns+1)
        for i,v in enumerate(count):
            after[i] += v*3**i
            if i<columns:
                after[i+1] += v*(3**columns-3**i)
        count = after
    require(sum(count)==3**(columns*rows),"rank recurrence lost some matrices")
    return Fraction(count[-1],sum(count))


def fraction(f):
    return {"numerator":f.numerator,"denominator":f.denominator}


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--output",type=Path,required=True)
    ap.add_argument("--gp",default="gp")
    ap.add_argument("--cc",default="cc")
    ap.add_argument("--include",action="append",default=[])
    ap.add_argument("--mpfr-lib",default="-lmpfr")
    ap.add_argument("--rerun-classgroups",action="store_true")
    a = ap.parse_args()
    out = a.output.resolve()
    out.mkdir(parents=True,exist_ok=True)
    require(not any(out.iterdir()),"choose a fresh output directory")
    options = ["--gp",a.gp,"--cc",a.cc,"--mpfr-lib",a.mpfr_lib]
    for include in a.include:
        options.extend(("--include",include))
    if a.rerun_classgroups:
        options.append("--rerun-classgroups")
    t = replay("verify.py","tower",out,options)/"receipt.json"
    paths = replay("probe-minimum/verify.py","probe-minimum",out,["--gp",a.gp])
    pm = paths/"receipt.json"
    primes = json_at(paths/"finite-descent"/"prime-products.json")[0]["rows"]
    layers,common = exact_groups(json_at(t),json_at(pm),primes)
    samples = {}
    for r in range(1,10):
        val = rank_fraction(3,r)
        expected = prod(Fraction(1)-Fraction(3**i,3**r) for i in range(3)) if r>=3 else Fraction(0)
        require(val==expected,"independent rank recurrence disagrees with the product formula")
        samples[r] = fraction(val)
    q = rank_fraction(2,2)
    value = q/layers[2]["S_order"]**2
    require(q==Fraction(16,27) and value==Fraction(16,3**93),"wrong conditional two-prime density")
    result = {"status":"PORTABLE_PROBE_DENSITY_CHECKED","exit_code":0,"modulus":M,
              "method":"Kummer theory and Chebotarev joined to exact finite rank counts",
              "input_receipts_sha256":{"tower":digest(t),"probe-minimum":digest(pm)},
              "source_sha256":digest(Path(__file__)),"layers":layers,"common_fixed_3_torsion":common,
              "DVR":dvr(),"full_equations":{"formula":"r<3: 0; r>=3: product_(i=0..2)(1-3^(i-r))",
                                           "values_for_r_1_through_9":samples},
              "given_exponent_two_primes":{"density":fraction(value),"rank_given_S2_trivial":fraction(q),
                  "single_prime_S2_trivial":fraction(Fraction(1,layers[2]["S_order"])),
                  "specific_two_prime_tuple":None}}
    (out/"receipt.json").write_text(json.dumps(result,sort_keys=True,indent=2)+"\n")
    print(result["status"],flush=True)


if __name__=="__main__":
    main()
