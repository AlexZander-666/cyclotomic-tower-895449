#!/usr/bin/env python3
"""Replay the denominator-31 and denominator-961 norm witnesses exactly."""
from argparse import ArgumentParser
from fractions import Fraction
from itertools import product
import json
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from ring import PolynomialField


def polynomial(coefficients, argument):
    value = 0
    for c in reversed(coefficients):
        value = value * argument + c
    return value


def hensel(coefficients, root, q, precision):
    modulus = q
    for _ in range(1, precision):
        lifts = [a for a in range(root, q*modulus, modulus)
                 if polynomial(coefficients, a) % (q*modulus) == 0]
        assert len(lifts) == 1
        root = lifts[0]
        modulus *= q
    return root


def charpoly(field, value):
    basis = [field.at([0]*i+[1], field.x) for i in range(field.degree)]
    power = field.one
    traces = [None]
    for _ in basis:
        power = field.mul(power, value)
        traces.append(sum(field.mul(power, b)[i] for i,b in enumerate(basis)))
    coeff = [Fraction(1)]
    for k in range(1, field.degree+1):
        coeff.append(-sum(coeff[k-i]*traces[i] for i in range(1,k+1))/k)
    assert all(c.denominator == 1 for c in coeff)
    return list(reversed(list(map(int, coeff))))


def arithmetic(data):
    field = PolynomialField(data["polynomial"])
    r,t,g,tau = [field.element(data[k]) for k in ("sqrt2","cubic_root","sigma","tau")]
    q = data["q"]
    zero = field.element([])
    eps = field.add(field.one, r)
    assert q == 31 and data["ell"] == 3457
    assert field.mul(r,r) == field.element([2]) and field.at(data["cubic"], t) == zero
    assert field.add(t, field.neg(r)) == field.x
    assert field.at(t,g) == field.at(data["relative_sigma"],t)
    assert field.at(r,g)==r and g!=field.x and field.at(g,field.at(g,g))==field.x
    assert field.at(t,tau)==t and field.at(r,tau)==field.neg(r) and field.at(tau,tau)==field.x

    result, absolute = {}, []
    roots_t = [a for a in range(q) if polynomial(data["cubic"], a) % q == 0]
    roots_r = [a for a in range(q) if (a*a - 2) % q == 0]
    assert roots_t == [2,11,17] and roots_r == [8,23]
    expected = {"old":{(2,23):-2,(11,23):2},
                "new":{(2,23):-1,(11,8):-1,(2,8):1,(11,23):1}}
    for name in ("old","new"):
        item = data["witnesses"][name]
        h, d = item["tower_denominator"], item["least_integer_denominator"]
        assert d == {"old":q*q,"new":q}[name]
        ab = list(zip(*item["pairs_by_t_power"], strict=True))
        x = field.add(field.at(ab[0],t),field.mul(r,field.at(ab[1],t)))
        x = field.mul(x,field.element([Fraction(1,h)]))
        if "absolute_power_basis" in item:
            assert x == field.element(item["absolute_power_basis"])
        assert field.relative_norm(x,g) == eps
        assert field.relative_norm(field.at(x,tau),g) == field.add(field.one,field.neg(r)) != eps
        absolute.append(x)
        char = charpoly(field,field.mul(x,field.element([d])))
        assert char[0] == -d**6
        if "numerator_characteristic_polynomial" in item:
            assert char == item["numerator_characteristic_polynomial"]

        local = {}
        for a,b in product(roots_t,roots_r):
            at = hensel(data["cubic"], a, q, 5)
            br = hensel([-2,0,1], b, q, 5)
            c = polynomial([u+br*v for u,v in item["pairs_by_t_power"]],at)*Fraction(d,h)
            res = c.numerator*pow(c.denominator,-1,q**5) % q**5
            assert res != 0
            vanishing = 0
            while res % q == 0:
                res //= q
                vanishing += 1
            local[a,b] = vanishing-(2 if name=="old" else 1)
        assert {key:v for key,v in local.items() if v} == expected[name]
        assert all(sum(local[a,b] for a in roots_t) == 0 for b in roots_r)
        assert sum(v<0 for v in local.values()) == item["pole_count"]
        assert q**(-min(local.values())) == d
        result[name] = {"least_integer_denominator":d, "pole_count":item["pole_count"],
                        "relative_norm":[1,1], "numerator_characteristic_polynomial":char,
                        "divisor":[[*key,val] for key,val in sorted(local.items())]}
    return result, absolute


def gp_literal(data):
    if isinstance(data, (list,tuple)):
        return "["+",".join(map(gp_literal,data))+"]"
    return str(Fraction(data))


def check_gps(data, gp, results, absolute):
    arguments = {"abs_poly":data["polynomial"], "cubic_root":data["cubic_root"],
                 "sqrt_two":data["sqrt2"], "cubic_polynomial":data["cubic"],
                 "sigma_coefficients":data["sigma"], "ell":data["ell"], "qq":data["q"],
                 "witness_coefficients":absolute}
    prefix = "".join(f"{key}={gp_literal(value)};\n" for key,value in arguments.items())
    run = subprocess.run([gp,"-fq","-s","256M"], input=prefix+(HERE/"class_check.gp").read_text(),
                         check=False,timeout=300,capture_output=True,text=True)
    assert run.returncode==0 and not run.stderr, (run.returncode,run.stdout,run.stderr)
    lines = run.stdout.splitlines()
    assert len(lines)==3 and lines[-1]=="CERTIFIED|12|[6, 2]|12", lines
    for i,name in enumerate(("old","new"),1):
        label,k,row = lines[i-1].split("|")
        assert label=="DIVISOR" and int(k)==i
        assert sorted(json.loads(row)) == results[name]["divisor"]


def main():
    p = ArgumentParser(description=__doc__)
    p.add_argument("--gp", default="gp")
    args = p.parse_args()
    data = json.loads((HERE/"certificate.json").read_bytes())
    results, absolute = arithmetic(data)
    check_gps(data,args.gp,results,absolute)
    print(json.dumps({"status":"SQUAREFREE_DENOMINATOR_CERTIFIED","conductor":3457,"q":31,
                      "class_group":[6,2],"ordered_single_pole_quotients_excluded":12,
                      "minimum_simple_poles":2,"witnesses":results},indent=2,sort_keys=True))


if __name__=="__main__":
    main()
