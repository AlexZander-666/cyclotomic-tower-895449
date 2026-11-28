"""Find the first vertical norm defect by certified base and upper unit groups."""

from fractions import Fraction
from hashlib import sha256
import json
from math import gcd, isqrt, prod
from pathlib import Path
import subprocess

import rational_ring as small

HERE = Path(__file__).resolve().parent
LOWER = 7


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def primes(stop):
    return [s for s in range(LOWER,stop,4) if all(s%j for j in range(2,isqrt(s)+1))]


def decode(v):
    return [Fraction(c) for c in v]


def signed_coordinate(ring,value,coord,units):
    assert coord[-1] in (0,1) and len(coord)==len(units)+1
    lhs=ring.reduce([(-1)**coord[-1]])
    rhs=value
    for unit,e in zip(units,coord[:-1],strict=True):
        for _ in range(abs(e)):
            if e>=0:
                lhs=ring.mul(lhs,unit)
            else:
                rhs=ring.mul(rhs,unit)
    assert lhs==rhs


def check(s,data):
    assert data["pari"]==[2,15,4] and data["s"]==s and data["base_bnfcertify"]==1
    h=data["base_class_number"]
    assert h==prod(data["base_class_invariants"])
    assert data["base_poly"]==[(1-3*s)//4,-1,1]
    base=small.Ring(data["base_poly"])
    epsilon=decode(data["base_fundamental_unit"])
    conjugate=base.reduce([1,-1])
    assert base.mul(epsilon,base.eval(epsilon,conjugate)) in (base.one,base.reduce([-1]))
    if h%3:
        assert data["unit_index_by_class_number"]==1 and "upper_bnfcertify" not in data
        return {**data,"norm_index":1,"certification":"base_bnf_and_ambiguous_class_divisibility"}
    assert data["upper_bnfcertify"]==1 and data["upper_class_number"]==prod(data["upper_class_invariants"])
    upper=small.Ring(data["upper_poly"])
    w,t,sigma=(decode(data[f]) for f in ("base_w_in_upper","t_in_upper","sigma_in_upper"))
    assert upper.degree==6 and upper.eval(data["base_poly"],w)==[0]*6
    assert upper.eval([1,-3,0,1],t)==[0]*6
    sigma_sq=upper.eval(sigma,sigma)
    assert len({tuple(v) for v in (upper.x,sigma,sigma_sq)})==3
    assert upper.eval(upper.polynomial,sigma)==[0]*6 and upper.eval(sigma_sq,sigma)==upper.x
    assert upper.eval(w,sigma)==w and upper.eval(t,sigma)==upper.eval([2,0,-4,0,1],t)
    units=[decode(v) for v in data["upper_signed_fundamental_system"]]
    assert len(units)==6 and units[0]==upper.reduce([-1])
    signed=data["norms_in_base_signed_coordinates"]
    for unit,coordinates,exponents in zip(units,data["norms_in_base_power_basis"],signed,strict=True):
        actual=upper.mul(upper.mul(unit,upper.eval(unit,sigma)),upper.eval(unit,sigma_sq))
        assert upper.eval(coordinates,w)==actual
        signed_coordinate(base,coordinates,exponents,[epsilon])
    assert signed[0]==[0,1]
    lifted=data["upper_epsilon_signed_coordinates"]
    signed_coordinate(upper,upper.eval(epsilon,w),lifted,units[1:])
    assert sum(x*y[0] for x,y in zip(lifted[:-1],signed[1:],strict=True))==3
    g=gcd(*(v[0] for v in signed))
    assert g in (1,3) and g==data["unit_index_by_certified_norms"]
    return {**data,"norm_index":g,"certification":"both_bnfs_and_exact_norm_coordinates"}


def execute(out,s,gp):
    folder=out/f"s{s}"
    folder.mkdir()
    inp,stdout,stderr,exit_file=[folder/name for name in ("input.gp","stdout","stderr","exit")]
    inp.write_text(f"s={s};\n"+(HERE/"first.gp").read_text())
    argv=[gp,"-q","-f","-s","128M",inp.name]
    with stdout.open("wb") as fo,stderr.open("wb") as fe:
        p=subprocess.run(argv,cwd=folder,stdout=fo,stderr=fe,timeout=120,check=False)
    exit_file.write_text(f"{p.returncode}\n")
    lines=stdout.read_text().splitlines()
    assert p.returncode==0 and not stderr.stat().st_size,(s,p.returncode,stderr.read_text(),lines[-3:])
    assert lines[-1]=="FIRST_NORM_DEFECT_CASE_CERTIFIED"
    items=[line.split("|",1) for line in lines[:-1]]
    data={k.lower():json.loads(v) for k,v in items}
    assert len(items)==len(data)
    result=check(s,data)
    result["raw_gp_sha256"]={f.name:digest(f) for f in (inp,stdout,stderr,exit_file)}
    return result
