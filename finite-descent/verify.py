#!/usr/bin/env python3
"""Check both named finite descents with exact modular and polynomial arithmetic."""
import argparse
from itertools import combinations, product
import json
from math import prod
from pathlib import Path
import runpy
import subprocess
import sys

import hashlib


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

if hasattr(sys, "set_int_max_str_digits"):
    sys.set_int_max_str_digits(0)

HERE = Path(__file__).resolve().parent
DATA = HERE/"data"
TARGET = {2: [(0,0)], 3: [(0,0),(1,1),(2,2)]}
F = 895449
M = 729
L = M//3


def identity(n):
    return [[int(i==j) for j in range(n)] for i in range(n)]


def dot(xs,ys):
    return sum(x*y for x,y in zip(xs,ys,strict=True))


def centered(x,modulus):
    return (x+modulus//2)%modulus-modulus//2


def count_divisor(x,modulus):
    d = 1
    while d < modulus and x % (3*d) == 0:
        d *= 3
    return d


def system(rows,n,modulus):
    A,B,indices = [],[],[]
    for probe in rows:
        logs = [v%modulus for v in probe[f"n{n}"]]
        assert len(logs) == 3**n
        delta = [(modulus//3)*v%modulus for v in probe["delta_logs"]]
        for j in range(len(logs)):
            A.append(logs[j:]+logs[:j])
            B.append(delta[:])
            indices.append((probe["p"],j))
    return A,B,indices


class Reduction:
    """Row and column operations over Z/3^h, with dual and primal coordinates."""

    def __init__(self,original_A,original_B,modulus,keep_operations=False):
        self.original_A = original_A
        self.original_B = original_B
        self.M = modulus
        A = [r[:] for r in original_A]
        B = [r[:] for r in original_B]
        row_count,width = len(A),len(A[0])
        U,V = identity(row_count),identity(width)  # U by rows, V by columns.
        divisors = []
        operations = []

        def record(*op):
            if keep_operations:
                operations.append(op)

        def subtract(target,source,c):
            return [(a-c*b)%modulus for a,b in zip(target,source,strict=True)]

        for k in range(width):
            d,i,j = min((count_divisor(A[i][j],modulus),i,j)
                        for i in range(k,row_count) for j in range(k,width))
            if d == modulus:
                break
            if i != k:
                A[i],A[k] = A[k],A[i]
                B[i],B[k] = B[k],B[i]
                U[i],U[k] = U[k],U[i]
                record("swap_rows",i,k)
            if j != k:
                for row in A:
                    row[j],row[k] = row[k],row[j]
                V[j],V[k] = V[k],V[j]
                record("swap_columns",j,k)
            assert A[k][k] % d == 0
            unit = pow(A[k][k]//d,-1,modulus)
            A[k] = [x*unit%modulus for x in A[k]]
            B[k] = [x*unit%modulus for x in B[k]]
            U[k] = [x*unit%modulus for x in U[k]]
            record("multiply_row",k,unit)
            assert A[k][k] == d
            for i in range(k+1,row_count):
                c,r = divmod(A[i][k],d)
                assert r == 0
                if c:
                    A[i] = subtract(A[i],A[k],c)
                    B[i] = subtract(B[i],B[k],c)
                    U[i] = subtract(U[i],U[k],c)
                    record("subtract_row",i,k,c)
            assert all(A[i][k] == 0 for i in range(row_count) if i != k)
            for j in range(k+1,width):
                c,r = divmod(A[k][j],d)
                assert r == 0
                if c:
                    for row in A:
                        row[j] = (row[j]-c*row[k])%modulus
                    V[j] = subtract(V[j],V[k],c)
                    record("subtract_column",j,k,c)
            divisors.append(d)
        for i,row in enumerate(A):
            for j,value in enumerate(row):
                assert value == (divisors[i] if i==j and i<len(divisors) else 0)
        self.divisors = divisors+[modulus]*(row_count-len(divisors))
        self.width = width
        self.U,self.V,self.B = U,V,B
        self.operations = operations

    def compatible(self,st):
        return all(dot(row,st)%d==0 for row,d in zip(self.B,self.divisors))

    def exponent_vector(self,st):
        assert self.compatible(st)
        diagonal = [(dot(row,st)%self.M)//d for row,d in zip(self.B[:self.width],self.divisors[:self.width])]
        e = [centered(dot(row,diagonal),self.M) for row in zip(*self.V)]
        assert all(dot(row,e)%self.M==dot(rhs,st)%self.M for row,rhs in zip(self.original_A,self.original_B))
        return e

    def dual_certificate(self,needed,labels):
        modulus = self.M
        scale = modulus//3
        raw = [(row,u) for row,u,d in zip(self.B,self.U,self.divisors) if d==modulus and any(row)]
        assert raw and all(all(c%scale==0 for c in row) for row,_ in raw)
        result = []
        for wanted in needed:
            candidate = []
            for row,u in raw:
                for a in (1,2):
                    if [a*c%modulus for c in row] == wanted:
                        candidate.append([centered(a*x,modulus) for x in u])
            if not candidate:
                for (a,u),(b,v) in combinations(raw,2):
                    for c,d in product((1,2),repeat=2):
                        if [(c*x+d*y)%modulus for x,y in zip(a,b)] == wanted:
                            candidate.append([centered(c*x+d*y,modulus) for x,y in zip(u,v)])
            weights = min(candidate,key=lambda v:(sum(x!=0 for x in v),sum(map(abs,v)),v))
            assert all(dot(weights,col)%modulus==0 for col in zip(*self.original_A))
            assert [dot(weights,col)%modulus for col in zip(*self.original_B)]==wanted
            result.append({"right_side_vector_mod_729":wanted,
                           "normalized_constraint_mod_3":[c//scale for c in wanted],
                           "terms":[{"p":p,"shift":j,"coefficient":c}
                                    for (p,j),c in zip(labels,weights) if c]})
        return result

    def kernel_factors(self):
        return [d for d in self.divisors[:self.width] if d>1]


def certificate(rows,n,output):
    A,B,labels = system(rows,n,M)
    reduced = Reduction(A,B,M,keep_operations=True)
    factors = reduced.kernel_factors()
    assert factors == ([9,9,243] if n==2 else [9,27,243])
    dual = reduced.dual_certificate([[L,0],[0,L]] if n==2 else [[L,2*L]],labels)
    all_pairs = []
    for st in product(range(3),repeat=2):
        if reduced.compatible(st):
            assert st in TARGET[n]
            all_pairs.append({"s_t":st,"status":"ALLOWED","exponent_vector":reduced.exponent_vector(st)})
        else:
            assert st not in TARGET[n]
            index = next(i for i,row in enumerate(dual) if dot(row["right_side_vector_mod_729"],st)%M)
            residual = dot(dual[index]["right_side_vector_mod_729"],st)%M
            all_pairs.append({"s_t":st,"status":"EXCLUDED","dual_index":index,"residual_mod_729":residual})
    proof = output/f"level-{n}-operations.json"
    proof.write_text(json.dumps({"indices":labels,"modulus":M,"operations":reduced.operations,
                                 "diagonal":reduced.divisors[:reduced.width],
                                 "right_side_after_rows":reduced.B},separators=(",",":"))+"\n")
    return {"level":n,"rows":len(A),"unit_coordinates":len(A[0]),
            "homogeneous_kernel_factors":factors,"homogeneous_kernel_order":prod(factors),
            "homogeneous_kernel_exponent":max(factors),
            "smith_transcript":{"path":proof.name,"sha256":sha(proof)},
            "dual":dual,"all_pairs":all_pairs}


def verify_base(path):
    field,marker = path.read_text().splitlines()
    bits = field.split("|")
    assert bits[:3] == ["CLASS",str(F),"[9, 3]"]
    x,y = (json.loads(s.removesuffix("~")) for s in bits[3:])
    assert (dot((x[0],-x[1]),(y[1],y[0]))%3)!=0
    assert marker=="VERIFIED|bnfcertify=1|P=(2,w)|Q=(5,w-1)|P^9|Q^3"
    return {"P_class":x,"Q_class":y,"class_group":[9,3],"bnfcertify":1,"output_sha256":sha(path)}


def write(path,data):
    tmp = path.with_suffix(".tmp")
    tmp.write_text(json.dumps(data,indent=2)+"\n")
    tmp.replace(path)


def main():
    if not __debug__:
        raise RuntimeError("run this verifier with Python assertions enabled")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--output",type=Path,required=True)
    cli.add_argument("--gp",default="gp")
    args = cli.parse_args()
    args.output.mkdir(parents=True,exist_ok=True)
    if any(args.output.iterdir()):
        raise ValueError("choose a fresh output directory")

    input_file = DATA/"inputs.json"
    data = json.loads(input_file.read_bytes())
    assert (data["q"],data["f"])==(298483,F) and len(data["batches"])==1
    evaluator = runpy.run_path(str(HERE/"residues.py"))
    assert evaluator["is_prime"](data["q"]) and data["q"]%8==3
    batches,count = evaluator["process"](data["batches"],data["q"],F,data["basis"])
    assert len(batches)==1 and batches[0]["h"]==8
    rows = batches[0]["rows"]
    primes = [r["p"] for r in rows]
    assert primes==[27416857483,50917021039,58750408891]
    write(args.output/"prime-products.json",batches)

    base_input = DATA/"base.gp"
    base_stdout = args.output/"quadratic.stdout"
    p = subprocess.run([args.gp,"-q","-f"],input=base_input.read_bytes(),
                       capture_output=True,check=False,timeout=90)
    base_stdout.write_bytes(p.stdout)
    (args.output/"quadratic.stderr").write_bytes(p.stderr)
    if p.returncode or p.stderr:
        raise ValueError("quadratic PARI check failed")
    base = verify_base(base_stdout)

    gpath = HERE.parent/"ideal-generator"
    gsource,gdata = (gpath/name for name in ("verify.py","candidate.json"))
    G = runpy.run_path(str(gsource))["verify"](gdata)
    assert G["status"]=="EXACT_PRINCIPAL_GENERATOR_CHECKED" and G["exit_code"]==0 and G["layer"]==3
    assert G["base_ideal"]["P9_hnf"]==[[512,334],[0,1]] and G["base_ideal"]["Q3_hnf"]==[[125,54],[0,1]]
    assert [G["base_ideal"]["alpha_absolute_norm"],G["relative_norm_G"]]==[64000,40]
    write(args.output/"explicit-generator-check.json",G)

    layers = {n:certificate(rows,n,args.output) for n in (2,3)}
    assert all(model["homogeneous_kernel_exponent"]==L<M for model in layers.values())
    result = {
        "status":"PORTABLE_FINITE_DESCENT_CHECKED","exit_code":0,"f":F,"modulus":M,"L":L,
        "selected_primes":primes,"recomputed_original_linear_factors":count,"quadratic":base,
        "layers":layers,"no_higher_class_group_or_stable_module_input":True,
        "kernels_in_P_Q_coordinates":{"2":[[0,0]],"3":[[0,0],[3,1],[6,2]]},
        "source_sha256":{"verify.py":sha(Path(__file__)),"residues.py":sha(HERE/"residues.py"),
                         "data/base.gp":sha(base_input),"data/inputs.json":sha(input_file),
                         "ideal-generator/verify.py":sha(gsource),"ideal-generator/candidate.json":sha(gdata)},
        "artifacts":{file.name:sha(file) for file in sorted(args.output.iterdir())}
    }
    write(args.output/"receipt.json",result)
    print(result["status"],flush=True)


if __name__=="__main__":
    main()
