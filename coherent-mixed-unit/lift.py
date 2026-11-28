"""Exact directed mixed-unit arithmetic from the certified sextic bases."""

import gzip
from hashlib import sha256
import json
from pathlib import Path

from field import RealTowerRing, extract_bases, extract_gauss, power, solve

HERE = Path(__file__).resolve().parent
F = 895449


def demand(test, reason):
    if not test:
        raise ValueError(reason)


def identify(path):
    return {"path": str(path.relative_to(HERE)), "bytes": path.stat().st_size,
            "sha256": sha256(path.read_bytes()).hexdigest()}


def signed_coordinates(columns, exponents):
    return tuple(sum(a*b for a, b in zip(row, exponents, strict=True))
                 for row in zip(*columns))


def vectors(raw, count, exit_record):
    demand(exit_record.read_bytes() == b"0\n", "PARI/GP exit nonzero")
    lines = raw.read_text().splitlines()
    demand(lines[-1] == "CERTIFIED_BNF_AND_UNITS", "Missing BNF certification")
    data = {key: json.loads(value) for key, value in
            (line.split("|", 1) for line in lines[:-1])}
    demand(len(data) == len(lines) - 1 and data["PARI_VERSION"] == [2, 15, 4] and
           len(data["UNIT_BASIS"]) == count, "Malformed fixed field input")
    return data


def exact_lift(paths):
    prior = json.loads(paths["signed_actions"].read_bytes())
    direct = json.loads(paths["direct_W"].read_bytes())
    independent = json.loads(paths["independent_W"].read_bytes())
    demand(all(r["exit_code"] == 0 for r in (prior, direct, independent)), "Upstream receipt failure")

    def integral_coordinates(columns, value):
        raw = solve(columns, value)
        demand(all(x.denominator == 1 for x in raw), "Wrong integral lattice membership")
        return tuple(int(x) for x in raw)

    rings = [RealTowerRing(k, F) for k in range(2)]
    basis = []
    integrals = []
    gauss = []
    for k, real in enumerate(rings):
        raw = vectors(paths[f"bnf{k}"], 2 * real.degree - 1, paths[f"bnf{k}_exit"])
        demand(identify(paths[f"bnf{k}"])["sha256"] == prior["layers"][k]["pari_log"]["sha256"],
               "Wrong orientation of original BNF")
        units, integers = extract_bases(raw, real)
        basis.append(units)
        integrals.append(integers)
        gauss.append(extract_gauss(k, json.loads(gzip.decompress(paths[f"gauss{k}"].read_bytes())), real))

    def signed_unit(k, exponents, sign=0):
        real = rings[k]
        value = real.one
        for u, n in zip(basis[k], exponents, strict=True):
            if n:
                value = real.mul(value, power(real, u if n > 0 else real.inverse(u), abs(n)))
        return tuple((-1)**sign * x for x in value)

    def as_strings(vector):
        return [str(x) for x in vector]

    low, real = rings
    old = prior["layers"][1]
    for k in range(2):
        for u, recovered in zip(gauss[k], prior["layers"][k]["d_unit_exponents_and_sign"], strict=True):
            demand(u == signed_unit(k, recovered[:-1], recovered[-1]),
                   "Gauss unit changed oriented fundamental coordinates")
    demand(gauss[0][0] == signed_unit(0, (27,), 1), "Wrong base Gauss sign")
    for j, unit in enumerate(basis[1]):
        for name in ("tau", "gamma"):
            column, sign = old[f"{name}_free_columns"][j], old[f"{name}_sign_row"][j]
            demand(getattr(real, name)(unit) == signed_unit(1, column, sign),
                   f"Frozen signed {name} action failed on fundamental unit {j+1}")

    def down(value):
        shifted = real.gamma(value)
        result = real.mul(real.mul(value, shifted), real.gamma(shifted))
        demand(not any(result[i] for i in (1, 2, 4, 5)), "Cyclotomic norm missed the base field")
        return result[0], result[3]

    demand(down(gauss[1][0]) == low.inverse(gauss[0][0]), "Wrong Gauss norm orientation")
    t = real.basis[1]
    untwisted = real.gamma(t)
    demand(basis[1][1] == t and basis[1][0] == tuple(-x for x in untwisted),
           "The oriented t and its fourth-power conjugate do not match the named units")
    target = tuple(-x for x in t)
    demand(down(t) == (-1, 0) and down(target) == low.one, "Wrong cyclotomic sign")
    layer = direct["layers"][1]
    fresh = independent["layers"][1]
    w_basis = layer["w_free_columns"]
    tau = old["tau_free_columns"]
    tau_sign = old["tau_sign_row"]

    def norm_exponents(vector):
        image = signed_coordinates(tau, vector)
        return tuple(a+b for a,b in zip(vector, image, strict=True)), (
            sum(a*b for a,b in zip(tau_sign, vector, strict=True)) % 2)

    w1_columns = (0, -4, 2, -3, 0)
    unit_vec = signed_coordinates(w_basis, w1_columns)
    demand(unit_vec == (0, -4, -9, -9, 0) and
           norm_exponents(unit_vec) == ((0, 1, 0, 0, 0), 1),
           "W coordinates do not solve the exact signed quadratic norm equations")
    w1 = signed_unit(1, unit_vec)
    integral_coordinates(integrals[1], w1)
    integral_coordinates(integrals[1], real.inverse(w1))
    independent_w1 = integral_coordinates(fresh["w_free_columns"], unit_vec)
    demand(real.mul(w1, real.tau(w1)) == target, "Wrong exact horizontal norm target")

    ratio_free = tuple(a-b for a,b in zip(unit_vec, signed_coordinates(tau, unit_vec), strict=True))
    ratio_sign = norm_exponents(unit_vec)[1]
    direct_ratio_coords = integral_coordinates(layer["v_free_columns"], ratio_free)
    independent_ratio_coords = integral_coordinates(fresh["v_free_columns"], ratio_free)
    demand(direct_ratio_coords == (-2, 0, 3), "Wrong signed lift membership in the relative unit lattice")
    demand(signed_coordinates(layer["w_ratio_exponent_columns_in_v"], w1_columns) == direct_ratio_coords and
           sum(a*b for a,b in zip(layer["w_ratio_sign_row"], w1_columns, strict=True)) % 2 == ratio_sign,
           "Wrong independently checkable W to V basis comparison")
    ratio = real.mul(w1, real.inverse(real.tau(w1)))
    demand(ratio == signed_unit(1, ratio_free, ratio_sign) and
           real.mul(ratio, real.tau(ratio)) == real.one,
           "Wrong actual signed ratio in the relative unit group")

    w0 = down(w1)
    demand(w0 == low.one and low.mul(w0, low.tau(w0)) == low.one, "Wrong norm-coherent choice of base unit")
    wrong_sign = tuple(-x for x in w1)
    demand(down(wrong_sign) == (-1, 0) and real.mul(wrong_sign, real.tau(wrong_sign)) == target,
           "The negative sign control did not change the odd-degree norm")
    wrong_direction = real.gamma(w1)
    wrong_target = real.mul(wrong_direction, real.tau(wrong_direction))
    demand(wrong_target == real.gamma(target) and wrong_target != target, "The orientation is not determined")
    demand(real.mul(real.inverse(w1), real.inverse(real.tau(w1))) != target,
           "The inverted unit did not give a different horizontal norm")

    orbit_exponents = ((0, 1, 1), (1, 0, 0), (-1, -1, 1))
    quotient_representatives = tuple(tuple(x % 2 for x in row) for row in orbit_exponents)
    translated = target
    for a, b, e in orbit_exponents:
        demand(translated == signed_unit(1, (a, b, 0, 0, 0), e), "Oriented orbit representative differs")
        translated = real.gamma(translated)
    demand(translated == target and
           {tuple(x ^ y for x, y in zip(a, b, strict=True))
            for a in quotient_representatives for b in quotient_representatives} ==
           {(0, 0, 0), *quotient_representatives}, "The orbit does not fill the quadratic norm quotient")
    return {
        "status": "EXACT_COHERENT_MIXED_UNIT_VERIFIED",
        "exit_code": 0,
        "k1": {"fundamental_exponents": unit_vec, "unit_sign": 1,
               "W_direct_coordinates": w1_columns, "W_independent_coordinates": independent_w1,
               "V_ratio_direct_coordinates": direct_ratio_coords,
               "V_ratio_independent_coordinates": independent_ratio_coords,
               "V_ratio_sign": (-1)**ratio_sign,
               "quadratic_norm": "-t_1",
               "quadratic_norm_exact": as_strings(target),
               "exact_w1_basis": ["1", "t_1", "t_1^2", "sqrt(895449)", "sqrt(895449)*t_1", "sqrt(895449)*t_1^2"],
               "exact_w1": as_strings(w1),
               "norm_and_inverse_exact": True,
               "integral_w1_coordinates": integral_coordinates(integrals[1], w1),
               "orbit_signed_exponent_representatives": orbit_exponents,
               "orbit_on_quadratic_norm_classes_free_then_torsion": quotient_representatives},
        "k0": {"w0": "+1", "quadratic_norm": "+1", "unit_sign": 1,
               "exact_w0_in_1_sqrt_f": as_strings(w0),
               "w0_fundamental_exponent": 0, "W_base_basis_exponent": 0,
               "oriented_U0_identity": "U_(0,0) = -epsilon_0^27"},
        "controls": {"sign_reversal_k1": "horizontal norm unchanged, downward norm -1",
                     "gamma_twist_k1": {"exact_horizontal_norm": as_strings(wrong_target),
                                         "matches_wanted_orientation": False},
                     "inverse_horizontal_norm_rejected": True},
        "scope": {"exact_explicit_layers": [0, 1],
                  "higher_coherent_lifts": "Paper existence theorem with prescribed start. No higher coordinates computed."},
    }
