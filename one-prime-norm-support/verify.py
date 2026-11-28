#!/usr/bin/env python3
"""Check a certified one-prime norm example with exact fractions and PARI/GP."""
from argparse import ArgumentParser
from fractions import Fraction
from itertools import product
import json
from math import isqrt
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from ring import PolynomialField


def prime(n):
    return n > 1 and all(n % d for d in range(2, isqrt(n) + 1))


def finite_checks(data):
    ell, orders = data["ell"], data["orders"]
    assert ell == 3457 and prime(ell) and ell % 24 == 1
    roots = [r for r in range(ell) if r*r % ell == 2]
    assert len(roots) == 2
    assert all(pow(1+r, (ell-1)//3, ell) == 1 for r in roots)
    assert orders == [6, 2]
    group = set(product(*(range(m) for m in orders)))

    def act(columns, v):
        return tuple(sum(a*b for a,b in zip(row, v, strict=True)) % m
                     for row,m in zip(zip(*columns, strict=True), orders, strict=True))

    def sy(v):
        return act(data["sigma_class_columns"], v)

    def tau(v):
        return act(data["tau_class_columns"], v)

    assert all(sy(sy(sy(v))) == v and tau(tau(v)) == v and sy(tau(v)) == tau(sy(v))
               for v in group)
    simple = {v for v in group if sy(v) == v and any(v)}
    usable = {v for v in group if v[0] % 3}
    assert simple == {(2, 0), (4, 0)} and simple < usable
    q_checks = {}
    for row in data["prime_classes"]:
        q = row["q"]
        assert prime(q) and q % 8 in (1, 7) and pow(q, (ell-1)//3, ell) == 1
        values = list(map(tuple, row["classes"]))
        assert len(values) == 6 and set(values) <= group
        assert set(map(sy, values)) == set(values) == set(map(tau, values))
        q_checks[q] = [sum(v in simple for v in values), sum(v in usable for v in values)]
    assert q_checks == {23:[6, 6], 31:[0, 6], 113:[0, 0]}

    w = data["witness"]
    field = PolynomialField(data["polynomial"])
    r = field.element(data["sqrt2"])
    g = field.element(data["sigma"])
    x = field.element(w["element"])
    eps = field.add(field.one, r)
    t = field.element(data["cubic_root"])
    assert field.mul(r, r) == field.element([2])
    assert field.at(data["cubic"], t) == field.element([])
    assert field.add(t, field.neg(r)) == field.x
    assert field.at(r, g) == r and g != field.x and field.at(g, field.at(g, g)) == field.x
    assert field.relative_norm(x, g) == eps
    assert field.relative_norm(field.mul(x, x), g) == field.mul(eps, eps) != eps
    return q_checks, {"simple": str(Fraction(len(simple), len(group))),
                      "arbitrary": str(Fraction(len(usable), len(group)))}


def gp_expr(value):
    if isinstance(value, list):
        return "[" + ",".join(map(gp_expr, value)) + "]"
    return str(Fraction(value))


def verify(data, gp):
    q_checks, density = finite_checks(data)
    w = data["witness"]
    assignments = dict(ell=data["ell"], fcoeff=data["polynomial"], hcoeff=data["cubic"],
                       rcoeff=data["sqrt2"], tcoeff=data["cubic_root"], gcoeff=data["sigma"],
                       ibasis=data["integral_basis"], checks=sorted(q_checks), wq=w["q"],
                       taucoeff=data["tau"], genhnfs=data["generators_HNF"],
                       sycls=data["sigma_class_columns"], taucls=data["tau_class_columns"],
                       primeclasses=[r["classes"] for r in sorted(data["prime_classes"], key=lambda r:r["q"])],
                       wexp=w["exponent"], wprime=w["base_prime_HNF"], wcoeff=w["element"])
    prefix = "\n".join(f"{key}={gp_expr(value)};" for key,value in assignments.items())
    result = subprocess.run([gp, "-fq", "-s", "256M"], input=prefix+"\n"+(HERE/"replay.gp").read_text(),
                            capture_output=True, text=True, check=False, timeout=300)
    assert result.returncode == 0 and not result.stderr.strip(), (result.stdout, result.stderr)
    lines = result.stdout.splitlines()
    assert lines[0] == "FIELD|12|[6, 2]|3" and lines[-1] == "VERIFIED", result.stdout
    selected = {}
    witness_checked = False
    for row in lines[1:-1]:
        name, *values = row.split("|")
        parsed = list(map(json.loads, values))
        if name == "PRIME":
            q, n_simple, n_usable = parsed
            assert q not in selected
            selected[q] = [n_simple, n_usable]
        else:
            assert name == "WITNESS" and not witness_checked
            assert parsed == [w["q"], w["exponent"], w["fractional_HNF"], [1,1],
                              w["residue_pairs_t_sqrt2"]], parsed
            witness_checked = True
    assert witness_checked and selected == q_checks
    return {"status":"CERTIFIED", "conductor":data["ell"], "class_group":data["orders"],
            "class_number":12, "unit_norm_index":3, "prime_counts_simple_arbitrary":selected,
            "witness":{"q":w["q"], "ratio_exponent":w["exponent"], "relative_norm":[1,1],
                       "fractional_HNF":w["fractional_HNF"],
                       "residue_pairs_t_sqrt2":w["residue_pairs_t_sqrt2"]},
            "conditional_densities":density,
            "controls":["q=23 accepts a simple pair", "all six q=31 adjacent simple quotients fail",
                        "q=113 has nonprincipal prime classes with trivial 3-primary part",
                        "the squared witness has an incorrect norm and divisor"]}


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--gp", default="gp", help="PARI/GP executable")
    args = parser.parse_args()
    data = json.loads((HERE/"certificate.json").read_bytes())
    print(json.dumps(verify(data, args.gp), indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
