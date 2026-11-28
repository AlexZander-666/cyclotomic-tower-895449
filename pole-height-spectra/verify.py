#!/usr/bin/env python3
"""Verify all bundled Pareto tables and their two cubic algorithms."""
from fractions import Fraction
from pathlib import Path
import json
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from cayley import Classes
from solve import Model, points, solve, valuation_preimage


def check_two_algorithms(data, table):
    independent = Classes(data["orders"],data["sigma_columns"],data["tau_columns"],data["c"]).audit()
    by_class = {tuple(row["class"]):row["pareto_height_poles"] for row in independent["ordered_class_rows"]}
    assert {row["a"]:list(points(row)) for row in table["rows"]} == by_class
    if data["orders"]==[3,3]:
        row=next(row for row in independent["ordered_class_rows"] if row["class"]==(0,1))
        assert row["any_height_one_zero_one_pole"] == [[],[]]
        assert sorted(x["height"] for x in row["one_pole_bfs_in_two_cycles"]) == [2,4]


def check_3457(data, table):
    spectra = {row["a"]:[list(pair) for pair in points(row)] for row in table["rows"]}
    marked = {q:data["q_expected"][q] for q in data["q_classes"]}
    for q, classes in data["q_classes"].items():
        assert all(spectra[tuple(point)]==marked[q] for point in classes)
    assert marked == {"23":[[1,1]], "31":[[1,2],[2,1]], "113":[]}
    m = Model.from_data(data["p"],data["orders"],data["sigma_columns"],data["tau_columns"],data["c"])
    a = tuple(data["q31_start_class"])
    tau_a = m.act(m.tau,a)
    verified = []
    for raw in data["q31_attained_corners"]:
        v,w = raw["v"],raw["v_tau"]
        n,c1 = valuation_preimage(m,m.orbit(a),v)
        ns,c2 = valuation_preimage(m,m.orbit(tau_a),w)
        assert list(n)==raw["n"] and list(ns)==raw["n_tau"]
        assert m.add(c1,c2)==tuple(raw["recovered_class"])==m.c
        verified.append([-min((*v,*w)),sum(x<0 for x in (*v,*w))])
    assert verified == marked["31"]
    return marked, verified


def check_jordan(data, table):
    p = data["p"]
    signed_squares = {sign*x*x % p for x in range(1,p) for sign in (-1,1)}
    for row in table["rows"]:
        x,y = row["a"]
        if y:
            h = 2 if pow(y,-1,p) in signed_squares else 3
            assert points(row)==((1,2),(h,1))
        else:
            assert points(row)==(((1,1),) if x else ())


def main():
    models = json.loads((HERE/"models.json").read_bytes())
    assert len(models) == 3 and [m["p"] for m in models] == [3,3,5]
    reports = []
    for i,data in enumerate(models):
        table = solve(data,cross_check=True)
        counts = table["pareto_class_counts"]
        assert counts == data["expected_counts"]
        assert table["brute_control_patterns"] > 0
        report = {"scope":data["scope"],"p":data["p"],"row_count":len(table["rows"]),
                  "pareto_class_counts":counts,"brute_patterns":table["brute_control_patterns"]}
        if data["p"] == 3:
            check_two_algorithms(data,table)
            report["cayley_and_transport_match"] = True
        if i == 0:
            report["rational_split_prime_controls"],report["attained_q31_corners"] = check_3457(data,table)
            report["conditional_densities"] = {key:str(Fraction(count,len(table["rows"])))
                                               for key,count in counts.items()}
        else:
            check_jordan(data,table)
            report["closed_form_control"] = True
        reports.append(report)
    print(json.dumps({"status":"FINITE_POLE_HEIGHT_SPECTRA_REPLAYED","models":reports},
                     indent=2,sort_keys=True))


if __name__ == "__main__":
    main()
