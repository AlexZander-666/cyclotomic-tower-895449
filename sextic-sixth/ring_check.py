#!/usr/bin/env python3
"""Verify a named sextic generator by modular traces in an exact X-basis."""

import argparse
import gzip
import shlex
from fractions import Fraction as Rat
from hashlib import sha256
import json
from math import lcm
from pathlib import Path
import runpy
import subprocess
import sys

HERE = Path(__file__).resolve().parent
PKG = HERE.parent
CODE = HERE/"check_ring.c"
OLD = runpy.run_path(str(PKG/"sextic-generator/verify.py"))
require, mul, power, inv = (OLD[k] for k in ("require","multiply","power","inverse_cubic"))
CU = [1,-3,0,1]
F = 895449


def sha(path):
    d=sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda:f.read(1024**2),b""):
            d.update(chunk)
    return d.hexdigest()


def do(cmd,label,out):
    a,b = out/f"{label}.stdout",out/f"{label}.stderr"
    with a.open("xb") as p,b.open("xb") as q:
        r=subprocess.run(list(map(str,cmd)),stdout=p,stderr=q,capture_output=False,timeout=300,check=False)
    require(r.returncode==0,f"{label} exit {r.returncode}; see {b}")
    return {"stdout_sha256":sha(a),"stderr_sha256":sha(b),"exit_code":r.returncode}


def exact_powers(prepared,m,b_exponent):
    frac=lambda k:list(map(Rat,prepared[k]))
    beta,kappa,u,ui,nb=(frac(k) for k in ("beta","kappa","unit","unit_inverse","beta_norm"))
    require(len(beta)==6 and all(x.denominator==1 for x in u+ui) and mul(u,ui,CU)==[1,0,0],"bad cubic unit and inverse")
    require(OLD["signed_norm"](beta[:3],beta[3:],CU)==nb and mul(power(kappa,m,CU),u,CU)==nb,"wrong g1 principal power norm")
    gnorm=mul(kappa,u if b_exponent==1 else ui,CU)
    invnb=inv(nb)
    raw=[mul(beta[:3],invnb,CU),[-v for v in mul(beta[3:],invnb,CU)]]
    # 4a + mb = 1. Choose beta' = beta/u^(2a).
    a=(1-m*b_exponent)//4
    require(4*a+m*b_exponent==1,"bad Bezout coefficients")
    upower=power(u if a>=0 else ui,2*abs(a),CU)
    normalized=[mul(v,upower,CU) for v in raw]
    norm_raw=mul(power(gnorm,m,CU),invnb,CU)
    norm_raw_inverse=inv(norm_raw)
    require(all(v.denominator==1 for v in norm_raw+norm_raw_inverse)
            and mul(norm_raw,power(upower,2,CU),CU)==[1,0,0],"bad unnormalized or normalized quotient norm")
    return gnorm,raw,normalized,norm_raw,norm_raw_inverse,a


def integerize(blocks):
    d=lcm(*(v.denominator for b in blocks for v in b))
    return d,[[int(d*v) for v in b] for b in blocks]


def ring_params(path,n):
    data=json.loads(gzip.decompress(path.read_bytes()) if path.suffix==".gz" else path.read_bytes())
    d=3**n
    require(data["f"]==F and data["layer"]==n and data["degree"]==2*d,"incorrect candidate degree or field")
    den=int(data["denominator"])
    require(den>0,"nonpositive candidate denominator")
    blocks=[]
    for k in ("a","b"):
        c=[int(x) for x in data[f"numerator_{k}"]]
        require(len(c)==d,"wrong number of real coordinates")
        if k in data:
            require([Rat(x) for x in data[k]]==[Rat(x,den) for x in c],"rational and integer coordinate records disagree")
        blocks.append(c)
    if "field_polynomial_low_first" in data:
        field=runpy.run_path(str(PKG/"fifth-generator/verify.py"))["Real"](n)
        require(list(map(int,data["field_polynomial_low_first"]))==field.polynomial,"the candidate specifies a different real cyclotomic polynomial")
    return den,blocks


def check_candidate(candidate,prepared,out,n,m,bexp,wrong_lower,cc,flint_flags):
    out.mkdir(parents=True,exist_ok=True)
    require(not any(out.iterdir()),"use a fresh arithmetic output directory")
    prepared,params_sha=json.loads(prepared.read_bytes()),sha(prepared)
    den,blocks=ring_params(candidate,n)
    if n==6:
        require(prepared["status"]=="SEXTIC_G1_BETA_KAPPA_EXACT" and prepared["exit_code"]==0 and prepared["m"]==27,
                "no true oriented g1 HNF input")
    N,raw,norm,norm_raw,norm_raw_inv,a=exact_powers(prepared,m,bexp)
    pden,expected=integerize([N]);rden,r=integerize(raw);nden,z=integerize(norm)
    binary=out/"check_ring"
    logs={"compile":do([cc,"-O3","-std=c17","-Wall","-Wextra","-Werror",CODE,
                        *flint_flags,"-o",binary],"compile",out)}
    payload=out/"ring-input.txt"
    with payload.open("x") as f:
        f.write(f"{den} {pden} {rden} {nden} {wrong_lower**m}\n")
        for group in (*expected,*r,*z,*blocks):
            f.write(" ".join(map(str,group))+"\n")
    logs["arithmetic"]=do([binary,payload,n,m],"arithmetic",out)
    expected_stdout=["EXACT_NORM_AND_FIXED_SUBFIELD_CONTROLS|1",f"RAW_TRACE|1|{wrong_lower**m}",
                     f"NORMALIZED_TRACE|1|{wrong_lower**m}","SEXTIC_EXACT_RING_CHECKED"]
    require((out/"arithmetic.stdout").read_text().splitlines()==expected_stdout and (out/"arithmetic.stderr").stat().st_size==0,
            "exact integer norm or modular trace log differs")
    record={"status":"SEXTIC_EXACT_RING_CHECKED","exit_code":0,"layer":n,"power":m,"candidate_sha256":sha(candidate),
            "prepared_sha256":params_sha,"C_source_sha256":sha(CODE),"source_sha256":sha(Path(__file__)),
            "compiled_code_sha256":sha(binary),
            "integer_X_basis":"Z[X]/(X^(2d)+X^d+1), X primitive of order 3d",
            "real_to_cyclotomic_embedding":"t=X+X^-1; integrality checked in the cyclotomic integer basis, then descends to the real fixed ring",
            "relative_norm_G_low_cubic":list(map(str,N)),"raw_relative_unit_norm":list(map(str,norm_raw)),
            "raw_relative_unit_norm_inverse":list(map(str,norm_raw_inv)),"normalization":{"a":a,"b":bexp,"relative_norm":1},
            "actual_raw_trace_denominator":1,"actual_normalized_trace_denominator":1,"conjugate_trace_denominators":[wrong_lower**m]*2,
            "G_plus_one_changes_norm":True,"G_not_fixed_by_tau_or_top_order_three":True,"absolute_degree":2*3**n,
            "input_payload_sha256":sha(payload),"input_payload_bytes":payload.stat().st_size,"logs":logs}
    with (out/"receipt.json").open("x") as f:
        json.dump(record,f,sort_keys=True,indent=2);f.write("\n")
    print(record["status"],flush=True)
    return record


if __name__=="__main__":
    if hasattr(sys,"set_int_max_str_digits"):
        sys.set_int_max_str_digits(0)
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--candidate",type=Path,required=True)
    p.add_argument("--prepared",type=Path,required=True)
    p.add_argument("--output",type=Path,required=True)
    p.add_argument("--layer",type=int,default=6,choices=range(2,7))
    p.add_argument("--power",type=int,default=27)
    p.add_argument("--b",type=int,choices=(-1,1),default=-1)
    p.add_argument("--negative-base",type=int,default=269)
    p.add_argument("--cc",default="cc")
    p.add_argument("--flint-flags",default="-lflint -lgmp")
    a=p.parse_args()
    check_candidate(a.candidate,a.prepared,a.output,a.layer,a.power,a.b,a.negative_base,a.cc,shlex.split(a.flint_flags))
