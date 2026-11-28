"""Check signed unit coordinates and exact Hermite/Smith indices for six low fields."""

from fractions import Fraction
from hashlib import sha256
from itertools import combinations
import json
from math import gcd, prod
from pathlib import Path
import subprocess

import cyclotomic
import rational_ring as small

HERE = Path(__file__).resolve().parent
CASES = tuple((s, k) for s in (7, 19, 71) for k in (0, 1))


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def determinant(matrix):
    n=len(matrix)
    if not n:
        return 1
    a=[row.copy() for row in matrix]
    sign=old=1
    for j in range(n-1):
        pivot=next((i for i in range(j,n) if a[i][j]),None)
        if pivot is None:
            return 0
        if pivot!=j:
            a[j],a[pivot]=a[pivot],a[j]
            sign=-sign
        p=a[j][j]
        for i in range(j+1,n):
            for k in range(j+1,n):
                a[i][k],remain=divmod(p*a[i][k]-a[i][j]*a[j][k],old)
                assert remain==0
            a[i][j]=0
        old=p
    return sign*a[-1][-1]


def lattices(columns,actual,d):
    r=d-1
    H,smith,index=actual
    free=[v[:-1] for v in columns]
    previous=1
    result=[]
    for j in range(1,r+1):
        divisor=0
        for rows in combinations(range(r),j):
            for chosen in combinations(range(len(free)),j):
                value=determinant([[free[c][i] for c in chosen] for i in rows])
                divisor=gcd(divisor,value)
        assert divisor and divisor%previous==0
        result.append(divisor//previous)
        previous=divisor
    assert result==smith and index==prod(result)
    assert abs(determinant([list(row) for row in zip(*H)]))==index
    assert all(H[j][i]==0 for j in range(r) for i in range(j+1,r))
    for vector in free:
        remainder=vector.copy()
        for j in range(r-1,-1,-1):
            scalar,residue=divmod(remainder[j],H[j][j])
            assert residue==0
            remainder=[v-scalar*h for v,h in zip(remainder,H[j],strict=True)]
        assert not any(remainder)
    return {"hermite_columns":H,"smith_factors":result,"index":index}


def fractions(v):
    return [Fraction(x) for x in v]


def verify_power_coordinates(ring,fundamental,values,exponents):
    for unit,coord in zip(values,exponents,strict=True):
        lhs=ring.reduce([(-1)**coord[-1]])
        rhs=unit
        assert coord[-1] in (0,1) and len(coord)==ring.degree
        for epsilon,e in zip(fundamental,coord[:-1],strict=True):
            for _ in range(abs(e)):
                if e>=0:
                    lhs=ring.mul(lhs,epsilon)
                else:
                    rhs=ring.mul(rhs,epsilon)
        assert lhs==rhs


def ambient_eval(ring,v,arg):
    val=[0]*ring.d
    for c in reversed(v):
        val=ring.mul(val,arg)
        val[0]+=c
    return val


def check(prior,data):
    s,n,d=prior["s"],prior["n"],prior["d"]
    D=2*d
    assert data["pari"]==[2,15,4] and data["parameters"]==[s,n,d] and data["bnfcertify"]==[1,1]
    hH,hF=data["class_numbers"]
    assert [prod(v) for v in data["class_invariants"]]==[hH,hF]
    base=small.Ring(data["base_polynomial"])
    reduced=small.Ring(data["reduced_polynomial"])
    ambient=cyclotomic.CyclotomicRing(n,s)
    assert base.degree==d and reduced.degree==D
    t=ambient.powers(data["ambient_t_coordinates_sparse"])
    S=ambient.powers(prior["gauss_product_sparse"])
    theta=[x-y for x,y in zip(t,S,strict=True)]
    assert not any(ambient_eval(ambient,data["unreduced_polynomial"],theta))
    w,T,A,tau,gamma=map(lambda key: fractions(data[key]),(
        "unreduced_generator_in_reduced_basis","t_in_reduced_basis","sqrt_in_reduced_basis",
        "tau_in_reduced_basis","gamma_in_reduced_basis"))
    assert not any(reduced.eval(data["unreduced_polynomial"],w))
    assert w==[x-y for x,y in zip(T,A,strict=True)]
    assert reduced.mul(A,A)==reduced.reduce([3*s]) and not any(reduced.eval(data["base_polynomial"],T))
    assert reduced.eval(T,tau)==T and reduced.eval(A,tau)==[-x for x in A]
    assert reduced.eval(A,gamma)==A and reduced.eval(T,gamma)==reduced.eval([2,0,-4,0,1],T)
    assert reduced.eval(tau,tau)==reduced.x

    u_base=[fractions(v) for v in data["base_u_orbit"]]
    u,b,delta=([fractions(v) for v in data[name]] for name in
               ("upper_u_orbit","upper_beta_orbit","upper_delta_orbit"))
    assert [reduced.eval(v,T) for v in u_base]==u
    for x,y,c in zip(prior["u_beta_orbit_columns_sparse"],u+b,data["ambient_orbits_in_unreduced_basis"],strict=True):
        c=fractions(c)
        assert ambient_eval(ambient,c,theta)==ambient.powers(x)
        assert reduced.eval(c,w)==y
    torsion=reduced.one
    for v in u:
        torsion=reduced.mul(torsion,v)
    assert torsion==reduced.reduce([-1])
    for j in range(d):
        assert reduced.eval(b[j],tau)==b[d+j]
        assert reduced.mul(delta[j],b[d+j])==b[j]
        assert reduced.mul(delta[j],delta[d+j])==reduced.one

    uc,bc,dc=(data[name] for name in ("upper_u_signed_columns","upper_beta_signed_columns","upper_delta_signed_columns"))
    verify_power_coordinates(reduced,[fractions(v) for v in data["upper_fundamental_units"]],u+b+delta,uc+bc+dc)
    hc=data["base_u_signed_columns"]
    verify_power_coordinates(base,[fractions(v) for v in data["base_fundamental_units"]],u_base,hc)
    lower=lattices(hc,data["base_lattice"],d)
    beta=lattices(uc+bc,data["beta_lattice"],D)
    relative=lattices(uc+dc,data["delta_lattice"],D)
    predicted=[2**(d-1)*hF,2**(2*d-1)*hF]
    return {**data,"s":s,"k":prior["k"],"d":d,"base_eta_lattice":lower,"generated_with_beta":beta,
            "generated_with_delta":relative,"predicted_indices_beta_delta":predicted,
            "matches_prediction":[beta["index"],relative["index"]]==predicted and lower["index"]==hH}


def run_one(folder,prior,gp):
    folder.mkdir()
    inp,stdout,stderr,exit_file=(folder/name for name in ("input.gp","stdout","stderr","exit"))
    params={"s":prior["s"],"n":prior["n"],"kernel":prior["beta_kernel"],"lifts":prior["base_embedding_exponents"],
            "cosets":prior["field_embedding_exponents"],"gauss":prior["gauss_product_sparse"],
            "prior_beta":prior["positive_beta_sparse"],"prior_orbits":prior["u_beta_orbit_columns_sparse"],
            "powmod4":[pow(4,i,prior["n"]) for i in range(prior["d"])]}
    inp.write_text("".join(k+"="+json.dumps(v)+";\n" for k,v in params.items())+(HERE/"index.gp").read_text())
    argv=[gp,"-q","-f","-s","128M",inp.name]
    with stdout.open("wb") as fp,stderr.open("wb") as err:
        p=subprocess.run(argv,cwd=folder,stdout=fp,stderr=err,timeout=120,check=False)
    exit_file.write_text(f"{p.returncode}\n")
    lines=stdout.read_text().splitlines()
    assert p.returncode==0 and not stderr.stat().st_size and lines[-1]=="TWO_ORBIT_LATTICES_CERTIFIED", (prior["s"],prior["k"],stderr.read_text(),lines[-3:])
    pairs=[line.split("|",1) for line in lines[:-1]]
    data={k.lower():json.loads(v) for k,v in pairs}
    assert len(pairs)==len(data)
    result=check(prior,data)
    result["raw_gp_sha256"]={p.name:digest(p) for p in (inp,stdout,stderr,exit_file)}
    return result
