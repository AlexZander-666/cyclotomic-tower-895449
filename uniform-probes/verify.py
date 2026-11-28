#!/usr/bin/env python3
"""Replay two finite specializations of the uniform split-prime theorem."""

import argparse
from fractions import Fraction
from itertools import product
import json
from math import prod
from pathlib import Path
import runpy


HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
TOWER = runpy.run_path(str(ROOT / "verify.py"))
DENSITY = runpy.run_path(str(ROOT / "probe-density/verify.py"))
require = TOWER["require"]
run = TOWER["run"]
Q, F = 298483, 895449


def v3(n):
    exponent = 0
    while n % 3 == 0:
        n //= 3
        exponent += 1
    return exponent


def split_row(binary, seed, source_h, h, alphas, out):
    p, x, z, mu0 = (seed[k] for k in ("p", "x", "z", "mu"))
    M, M0 = 3**h, 3**source_h
    require(TOWER["certified_prime"](p) and (p-1) % (Q*M0) == 0 and 1 < z < p
            and pow(z,Q,p) == 1 and pow(x,243,p) == 1 != pow(x,81,p)
            and pow(mu0,M0,p) == 1 != pow(mu0,M0//3,p), "invalid split residue input")
    mu = pow(mu0,M0//M,p)
    lookup = {pow(mu,i,p):i for i in range(M)}
    lines = run([binary,p,x,z],f"split-{p}",out)
    tag, gauss = lines[0].split()
    gauss = int(gauss)
    require(tag == "GAUSS" and gauss*gauss % p == -Q % p, "invalid oriented Gauss sum")
    square_root = -gauss*(pow(x,81,p)-pow(x,-81,p)) % p
    w = (square_root-1)*pow(2,-1,p) % p
    require(square_root**2 % p == F, "invalid oriented square root")
    delta_logs = []
    for a,b in alphas:
        alpha, alpha_tau = (a+b*w) % p, (a-b*(w+1)) % p
        require(alpha and alpha_tau, "a base principal generator has zero residue")
        delta_logs.append(lookup[pow(alpha*pow(alpha_tau,-1,p) % p,(p-1)//M,p)])
    level4 = []
    for i,line in enumerate(lines[1:]):
        j,X,plus,minus = map(int,line.split())
        require(i == j and X == pow(x,pow(4,i,243),p) and plus and minus
                and (X-1)*plus*minus % p == (pow(X,Q,p)-1) % p, "invalid Legendre product")
        level4.append(lookup[pow(plus*pow(minus,-1,p) % p,(p-1)//M,p)])
    require(len(level4) == 81, "incomplete fourth-layer orbit")
    level3 = [-sum(level4[i::27]) % M for i in range(27)]
    level2 = [-sum(level3[i::9]) % M for i in range(9)]
    return {"p":p,"mu":mu,"sqrt_f":square_root,"v3_p_minus_1":v3(p-1),
            "delta_logs":delta_logs,"unit_logs":{2:level2,3:level3,4:level4}}


def gp_matrix(rows):
    return TOWER["matrix"](list(zip(*rows)))


def lattice_checks(gp, probes, h, out):
    M = 3**h
    script = ["default(nbthreads,1);"]
    for n in (2,3,4):
        d = 3**n
        A, D, E = [], [], []
        for row in probes:
            logs = row["unit_logs"][n]
            delta1,delta2 = row["delta_logs"]
            A.extend(logs[i:]+logs[:i] for i in range(d))
            D.extend([[M//3*delta1,M//3*delta2]]*d)
            E.extend([[M//9*delta1,M//3*delta2]]*d)
        script.extend((f"A={gp_matrix(A)}; D={gp_matrix(D)}; E={gp_matrix(E)};",
            f"H=mathnf(concat(A,{M}*matid({3*d}))); J=mathnf(concat(H,D));",
            f"K=mathnf(concat(A~,{M}*matid({d})));",
            f'print("ORDER|{n}|",{M}^{3*d}/abs(matdet(H)),"|",{M}^{3*d}/abs(matdet(J)),"|",matsnf(K));',
            "V=H^-1; W=J^-1; Z=mathnf(concat(H,E))^-1;"))
        for values in product(range(3), repeat=3):
            b = [M//3*c for c in values for _ in range(d)]
            script.append(f'print("FIXED|{n}|",denominator(V*{b}~),"|",denominator(W*{b}~),"|",denominator(Z*{b}~));')
        for i,j in product(range(3),repeat=2):
            script.append(f'print("CUBIC|{n}|{i}|{j}|",denominator(V*D*[{i},{j}]~));')
        if h >= 7:
            for i,j in product(range(9),range(3)):
                script.append(f'print("NINTH|{n}|{i}|{j}|",denominator(V*E*[{i},{j}]~));')
    transcript = ("\n".join(script)+"\n").encode()
    (out/f"lattices-h{h}.gp").write_bytes(transcript)
    lines = run([gp,"-q","-f","-s","384M"],f"lattices-h{h}",out,transcript)
    status = {n:{"unit_fixed":0,"cubic_augmented_fixed":0,"ninth_augmented_fixed":0,
                 "cubic_pairs":[],"ninth_pairs":[]} for n in (2,3,4)}
    for line in lines:
        kind,n,*results = line.split("|")
        layer = status[int(n)]
        if kind == "ORDER":
            unit,augmented,factors = results
            layer.update(unit_order=int(unit),cubic_augmented_order=int(augmented),
                         kernel=sorted(abs(i) for i in json.loads(factors) if abs(i)>1))
        elif kind == "FIXED":
            for name,value in zip(("unit_fixed","cubic_augmented_fixed","ninth_augmented_fixed"),results,strict=True):
                require(value in ("1","3"), "invalid fixed-3-torsion residue")
                layer[name] += value == "1"
        else:
            require(kind in ("CUBIC","NINTH"), "unexpected lattice output")
            i,j,denom = map(int,results)
            if denom == 1:
                layer[f"{kind.lower()}_pairs"].append([i,j])
    diag = [[0,0],[1,1],[2,2]]
    all3 = [list(pair) for pair in product(range(3),repeat=2)]
    for n,v in status.items():
        factors = [9,9,243] if n == 2 else [9,27,243]
        require(v["kernel"] == factors and v["unit_order"] == M**(3**n)//prod(factors)
                and v["cubic_augmented_order"] == v["unit_order"]*3**(4-n)
                and v["unit_fixed"] == 3**(n-1) and v["cubic_augmented_fixed"] == 27
                and v["cubic_pairs"] == {2:[[0,0]],3:diag,4:all3}[n], "incorrect cubic or unit result")
        if h >= 7:
            require(v["ninth_augmented_fixed"] == 27 and v["ninth_pairs"] ==
                    [[3*i,j] for i,j in v["cubic_pairs"]], "incorrect ninth-order test")
        else:
            del v["ninth_augmented_fixed"], v["ninth_pairs"]
    return status


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path,required=True)
    parser.add_argument("--gp",default="gp")
    parser.add_argument("--cc",default="cc")
    parser.add_argument("--include",action="append",default=[])
    parser.add_argument("--mpfr-lib",default="-lmpfr")
    parser.add_argument("--rerun-classgroups",action="store_true")
    args = parser.parse_args()
    out = args.output.resolve()
    out.mkdir(parents=True,exist_ok=True)
    require(not any(out.iterdir()), "choose a fresh output directory")
    options = ["--gp",args.gp,"--cc",args.cc,"--mpfr-lib",args.mpfr_lib]
    for path in args.include:
        options.extend(("--include",path))
    if args.rerun_classgroups:
        options.append("--rerun-classgroups")
    prior = DENSITY["replay"]("capitulation.py","capitulation",out,options)
    proof = DENSITY["json_at"](prior/"receipt.json")
    tower = DENSITY["json_at"](prior/"tower/receipt.json")
    require(proof["status"] == "CAPITULATION_AND_NAMED_LINE_CHECKED" and proof["exit_code"] == 0
            and tower["ideal"]["relations"] == ["243","27*T","9*T^2","T^3+54"]
            and proof["named_line"]["first_layers"] == {"P":5,"P^3":4,"Q":4,"P^3 Q":3},
            "the actual stable module or named capitulation input has changed")
    basis = DENSITY["json_at"](ROOT/"finite-descent/data/inputs.json")["basis"]
    alphas = [item["alpha"] for item in basis]
    require(TOWER["certified_prime"](Q) and pow(3,(Q-1)//2,Q) == Q-1, "wrong signed norm relation")
    batches = DENSITY["json_at"](HERE/"primes.json")
    cases = []
    for batch in batches:
        h,source = batch["h"],batch["source_precision"]
        rows = [split_row(prior/"tower/embeddings",p,source,h,alphas,out) for p in batch["primes"]]
        require(len({row["p"] for row in rows}) == 3, "need three distinct probes")
        support = min(row["v3_p_minus_1"] for row in rows)
        require(max(h,5) <= support, "prime does not split at replayed parameters")
        layers = lattice_checks(args.gp,rows,h,out)
        conditional = Fraction(16,27)/layers[2]["unit_order"]**2
        require(conditional == Fraction(16,3**(18*h-15)), "wrong conditional density")
        cases.append({"h":h,"direct_layers":[2,3,4],"split_layer_limit":support-1,
                      "split_precision_limit":support,"primes":rows,"layers":layers,
                      "conditional_two_prime_density":DENSITY["fraction"](conditional)})
    three = DENSITY["rank_fraction"](3,3)
    require(three == Fraction(416,729), "wrong three-probe rank fraction")
    result = {"status":"PORTABLE_UNIFORM_PROBES_CHECKED","exit_code":0,"cases":cases,
              "three_probe_density":DENSITY["fraction"](three),
              "theorem_parameters":{"min_h":6,"min_N":3,"all_27_classes_min_h":7},
              "replayed_highest_layer":4,"explicit_successful_two_prime_tuple":None,
              "capitulation_receipt_sha256":TOWER["digest"](prior/"receipt.json"),
              "prime_inputs_sha256":TOWER["digest"](HERE/"primes.json")}
    TOWER["write_json"](out/"receipt.json",result)
    print(result["status"],flush=True)


if __name__ == "__main__":
    main()
