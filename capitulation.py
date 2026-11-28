#!/usr/bin/env python3
"""Exact capitulation and norm maps from the frozen oriented module."""
import argparse
from collections import Counter
import csv
import hashlib
from itertools import product
import json
from math import gcd, lcm, prod
from pathlib import Path
import runpy
import subprocess
import sys

STABLE = 3
MAX_DEPTH = 5
LAST = STABLE + MAX_DEPTH
ORDERS = (243, 27, 9)
ZERO = (0, 0, 0)
EYE = ((1, 0, 0), (0, 1, 0), (0, 0, 1))
EXPECTED = [[3, 9], [3, 9, 27], [9, 27, 81], [9, 27, 243]]
HERE = Path(__file__).resolve().parent


def add(left, right):
    return tuple((a + b) % m for a, b, m in zip(left, right, ORDERS))


def mul(k, vector):
    return tuple(k * a % m for a, m in zip(vector, ORDERS))


def evaluate(matrix, vector, orders=ORDERS):
    return tuple(sum(a * b for a, b in zip(row, vector)) % m
                 for row, m in zip(zip(*matrix), orders))


def stable_action(source):
    c_raw = source["ideal"]["raw_gamma_columns"]
    basis = source["ideal"]["basis_e_Te_T2e"]
    assert source["ideal"]["gamma"] == "zeta -> zeta^4"
    assert source["ideal"]["relations"] == ["243", "27*T", "9*T^2", "T^3+54"]
    c = ((1, 1, 0), (0, 1, 1), (-54, 0, 1))
    assert all(evaluate(c_raw, v, ORDERS[::-1]) == evaluate(basis, w, ORDERS[::-1])
               for v, w in zip(basis, c))
    inverse = EYE
    for _ in range(3**STABLE - 1):
        inverse = tuple(evaluate(c, v) for v in inverse)
    assert tuple(evaluate(c, v) for v in inverse) == EYE
    a = []
    for i, n in enumerate(ORDERS):
        column = []
        for j, m in enumerate(ORDERS):
            coeff, rest = divmod(inverse[j][i] * m, n)
            assert rest == 0
            column.append(coeff % m)
        a.append(tuple(column))
    # Verify the complete pairing on basis elements.
    for i in range(3):
        for j in range(3):
            assert (a[i][j] * (243 // ORDERS[j]) -
                    inverse[j][i] * (243 // ORDERS[i])) % 243 == 0
    assert tuple(lcm(*(m // gcd(x, m) for x, m in zip(v, ORDERS))) for v in a) == ORDERS
    return tuple(a), c


def powers(matrix):
    table = [EYE]
    for _ in range(3**STABLE):
        table.append(tuple(evaluate(matrix, v) for v in table[-1]))
    assert table[-1] == EYE and table[9] != EYE
    return table[:-1]


def omega(i, gammas):
    g = gammas[3**i % len(gammas)]
    return tuple(add(v, mul(-1, w)) for v, w in zip(g, EYE))


def trace(i, m, gammas):
    length = 3**(m-i)
    period = 3**max(STABLE-i, 0)
    result = []
    for j in range(3):
        sums = [0, 0, 0]
        for index in range(min(length, period)):
            g = gammas[(index * 3**i) % len(gammas)]
            weight = (length - 1 - index) // period + 1
            for k, coeff in enumerate(g[j]):
                sums[k] += weight * coeff
        result.append(tuple(v % m0 for v, m0 in zip(sums, ORDERS)))
    return tuple(result)


def group_type(order_counts):
    exponents = []
    for k in range(MAX_DEPTH+1):
        count = sum(amount for order, amount in order_counts.items() if order <= 3**k)
        n = 0
        assert count > 0
        while count % 3 == 0:
            n += 1
            count //= 3
        assert count == 1
        exponents.append(n)
    increments = [b-a for a,b in zip(exponents, exponents[1:])] + [0]
    assert exponents[0] == 0 and all(a >= b >= 0 for a,b in zip(increments,increments[1:]))
    return [3**k for k,(a,b) in enumerate(zip(increments,increments[1:]),1) for _ in range(a-b)]


def describe(points, order):
    hist = Counter(order[p] for p in points)
    factors = group_type(hist)
    assert prod(factors) == len(points)
    return {"order": len(points), "invariant_factors": factors,
            "counts_by_element_order": dict(sorted(hist.items()))}


def generated(generators):
    output = {ZERO}
    for v in generators:
        length = lcm(*(m // gcd(x, m) for x, m in zip(v, ORDERS)))
        output = {add(a, mul(k, v)) for a in output for k in range(length)}
    return output


class Layer:
    def __init__(self, subgroup_columns, ambient, fixed_basis=None):
        self.subgroup_columns = subgroup_columns
        self.subgroup = generated(subgroup_columns)
        self.lookup = {}
        self.reps = []
        for v in ambient:
            if v not in self.lookup:
                self.reps.append(v)
                for s in self.subgroup:
                    self.lookup[add(v, s)] = v
        assert len(self.lookup) == len(ambient)
        assert len(self.reps)*len(self.subgroup) == len(ambient)
        self.order = {}
        for v in self.reps:
            length = 1
            while self.lookup[mul(length, v)] != ZERO:
                length *= 3
            self.order[v] = length
        self.profile = describe(self.reps, self.order)
        self.factor_orders = self.profile["invariant_factors"][::-1]
        self.basis = []
        self.coords = {ZERO: ()}
        for index, factor in enumerate(self.factor_orders):
            options = self.reps if fixed_basis is None else [fixed_basis[index]]
            chosen = next(v for v in options
                          if self.order[v] == factor and
                          all(self.lookup[mul(k,v)] not in self.coords for k in range(1,factor)))
            prev = self.coords
            self.coords = {self.lookup[add(w,mul(k,chosen))]: c+(k,)
                           for w,c in prev.items() for k in range(factor)}
            assert len(self.coords) == len(prev)*factor
            self.basis.append(chosen)
        assert len(self.coords) == len(self.reps)

    def coset(self, element):
        return self.lookup[element]

    def packet(self, gamma):
        return {**self.profile, "basis_orders_in_coordinate_order": self.factor_orders,
                "basis_lifts_in_stable_dual": self.basis,
                "omega_image_generator_lifts_in_stable_dual": self.subgroup_columns,
                "omega_image_order": len(self.subgroup),
                "gamma_columns": [self.coords[self.coset(evaluate(gamma,v))] for v in self.basis]}


def maps(layers, gammas):
    rows, maps_j, maps_n, first, strata = [], {}, {}, [], []
    for i in range(STABLE+1):
        source = layers[i]
        previous = set()
        first_here = {}
        for m in range(i, LAST+1):
            target = layers[m]
            trace_mat = trace(i, m, gammas)
            assert all(target.coset(evaluate(trace_mat,v)) == ZERO for v in source.subgroup_columns)
            assert all(source.coset(v) == ZERO for v in target.subgroup_columns)
            extension = {v:target.coset(evaluate(trace_mat,v)) for v in source.reps}
            norm = {v:source.coset(v) for v in target.reps}
            # Save the maps on abstract quotient bases and check both degree identities on them.
            assert all(norm[extension[v]] == source.coset(mul(3**(m-i),v)) for v in source.basis)
            assert all(extension[norm[v]] == target.coset(evaluate(trace_mat,v)) for v in target.basis)
            assert all(extension[source.coset(evaluate(gammas[1],v))] ==
                       target.coset(evaluate(gammas[1],extension[v])) for v in source.basis)
            assert all(norm[target.coset(evaluate(gammas[1],v))] ==
                       source.coset(evaluate(gammas[1],norm[v])) for v in target.basis)
            kernel = {v for v,a in extension.items() if a == ZERO}
            img = set(extension.values())
            norm_kernel = {v for v,a in norm.items() if a == ZERO}
            assert set(norm.values()) == set(source.reps)
            assert len(kernel)*len(img) == len(source.reps) and previous <= kernel
            newly = kernel - previous
            for v in newly:
                first_here[v] = m
            rows.append({"i": i,"m": m, "extension_columns": [target.coords[extension[v]] for v in source.basis],
                         "norm_columns": [source.coords[norm[v]] for v in target.basis],
                         "trace_columns_on_stable_dual": trace_mat,
                         "kernel": describe(kernel,source.order), "image": describe(img,target.order),
                         "norm_kernel": describe(norm_kernel,target.order),
                         "norm_image": source.profile, "first_capitulation_count": len(newly),
                         "first_capitulation_order_histogram": dict(sorted(Counter(source.order[v] for v in newly).items()))})
            maps_j[i,m], maps_n[i,m] = extension, norm
            previous = kernel
        assert set(first_here) == set(source.reps)
        first.append({"i":i, "last_nonzero_first_capitulation_layer":
                      max(m for v,m in first_here.items() if v != ZERO),
                      "by_m": dict(sorted(Counter(first_here.values()).items()))})
        if i < STABLE:
            strata.extend((i, *source.coords[v], *([0]*(3-len(source.coords[v]))), source.order[v], first_here[v])
                          for v in source.reps)
    return rows, maps_j, maps_n, first, strata


def compositions(layers, gammas, js, ns):
    counts = Counter()
    for i in range(STABLE+1):
        for m in range(i,LAST+1):
            for k in range(m,LAST+1):
                # Beyond stability the quotient representatives agree.
                forward = js[m,k].__getitem__ if m <= STABLE else (lambda x: mul(3**(k-m),x))
                down = ns[m,k].__getitem__ if m <= STABLE else (lambda x: x)
                for v in layers[i].basis:
                    assert forward(js[i,m][v]) == js[i,k][v]
                    assert down(js[i,k][v]) == layers[m].coset(mul(3**(k-m),js[i,m][v]))
                    counts["extension_transitivity_on_basis"] += 1
                    counts["down_after_extension_on_basis"] += 1
                for v in layers[k].basis:
                    assert ns[i,m][down(v)] == ns[i,k][v]
                    counts["norm_transitivity_on_basis"] += 1
                for v in layers[m].basis:
                    assert ns[i,k][forward(v)] == layers[i].coset(mul(3**(k-m),ns[i,m][v]))
                    counts["long_norm_after_upper_extension_on_basis"] += 1
                # This independently checks the group-ring transfer identity on the stable dual.
                for v in EYE:
                    assert evaluate(trace(m,k,gammas),evaluate(trace(i,m,gammas),v)) == evaluate(trace(i,k,gammas),v)
                    counts["trace_product_on_stable_basis"] += 1
    return dict(counts)


def stable_tail():
    exponents = (5, 3, 2)
    rows = []
    previous = 0
    for d in range(MAX_DEPTH+1):
        kernel = [3**min(e,d) for e in exponents[::-1] if min(e,d)>0]
        image = [3**max(0,e-d) for e in exponents[::-1] if e>d]
        count = prod(kernel)
        rows.append({"step":d, "kernel":kernel, "image":image, "first_capitulation_count":count-previous})
        previous = count
    return {"scope":"i>=3, m=i+d", "j":"multiplication by 3^d", "norm":"identity",
            "kernel_formula":"nontrivial factors 3^min(d,e) for e in (2,3,5)",
            "image_formula":"nontrivial factors 3^max(0,e-d) for e in (2,3,5)",
            "rows":rows, "all_zero_from_step":MAX_DEPTH}

def maps_to_line(maps_j, layer):
    return sorted(layer.coords[v] for v,w in maps_j[0,3].items() if w==ZERO)


def file_hash(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--gp", default="gp")
    parser.add_argument("--cc", default="cc")
    parser.add_argument("--include", action="append", default=[])
    parser.add_argument("--mpfr-lib", default="-lmpfr")
    parser.add_argument("--rerun-classgroups", action="store_true")
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    if any(args.output.iterdir()):
        raise ValueError("choose a fresh output directory")
    tower = args.output / "tower"
    command = [
        sys.executable, "-I", "-B", str(HERE/"verify.py"),
        "--output", str(tower), "--gp", args.gp, "--cc", args.cc,
        "--mpfr-lib", args.mpfr_lib,
    ]
    for path in args.include:
        command.extend(("--include", path))
    if args.rerun_classgroups:
        command.append("--rerun-classgroups")
    with (args.output/"tower.stdout").open("wb") as stdout:
        subprocess.run(command, stdout=stdout, check=True, timeout=1500)
    source_path = tower / "receipt.json"
    source = json.loads(source_path.read_text())
    source_sha256 = file_hash(source_path)
    assert source["status"] == "PORTABLE_CERTIFICATE_CHECKED" and source["exit_code"] == 0
    assert source["f"] == 895449
    a,c = stable_action(source)
    gammas = powers(a)
    ambient = list(product(*(range(m) for m in ORDERS)))
    layers = [Layer(omega(i,gammas),ambient,EYE if i==STABLE else None) for i in range(STABLE+1)]
    assert [layer.profile["invariant_factors"] for layer in layers] == EXPECTED
    layers.extend([layers[-1]] * (LAST-STABLE))
    rows, js, ns, first, strata = maps(layers,gammas)
    checks = compositions(layers,gammas,js,ns)
    stable = stable_tail()
    for row, tail in zip((r for r in rows if r["i"]==3),stable["rows"],strict=True):
        assert row["kernel"]["invariant_factors"]==tail["kernel"]
        assert row["image"]["invariant_factors"]==tail["image"]
        assert row["first_capitulation_count"]==tail["first_capitulation_count"]
    csv_path = args.output / "first-capitulation.csv"
    with csv_path.open("w",newline="") as stream:
        writer = csv.writer(stream,lineterminator="\n")
        writer.writerow(("i","coordinate_0","coordinate_1","coordinate_2","element_order","first_layer"))
        writer.writerows(strata)
    named = runpy.run_path(str(HERE/"named_line.py"))["check"](
        args.gp, args.output, tower, layers, maps_to_line(maps_j=js, layer=layers[0]), rows, a
    )
    packet = {
        "schema":1,"status":"CAPITULATION_AND_NAMED_LINE_CHECKED","exit_code":0,"f":895449,"stable_layer":3,
        "source_receipt_sha256":source_sha256, "script_sha256":file_hash(Path(__file__)),
        "coordinate_convention":"abstract additive basis e,Te,T^2e for C and the weighted dual basis for A",
        "column_convention":"images of source basis vectors are listed as columns",
        "stable_dual_coordinate_orders":ORDERS, "gamma_C_columns":c, "gamma_A_columns":a,
        "raw_gamma_C_columns":source["ideal"]["raw_gamma_columns"],
        "layers":[{"i":i,**layer.packet(a)} for i,layer in enumerate(layers[:STABLE+1])],
        "coverage":{"minimum_i":0,"maximum_i":3,"minimum_m":"i","maximum_m":LAST,
                    "identity_counted_as_first_layer_i":True,"stable_i_tail":"i>=3"},
        "rows":rows,"named_line":named,"first_capitulation":first,"stable_tail":stable,"composition_checks":checks,
        "first_capitulation_csv":{"path":csv_path.name,"sha256":file_hash(csv_path),
                                  "unstable_class_rows":len(strata),"coordinate_padding":0},
    }
    temp = args.output/"receipt.tmp"
    temp.write_text(json.dumps(packet,indent=2)+"\n")
    temp.replace(args.output/"receipt.json")
    for line in first:
        print(f"i={line['i']}: {line['by_m']}")
    print(packet["status"],flush=True)


if __name__ == "__main__":
    main()
