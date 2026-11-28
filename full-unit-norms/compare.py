"""Cross-check the actual direct receipt against the independent signed lattices."""

from fractions import Fraction
import importlib.util
from math import prod
from pathlib import Path

HERE = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("full_independent", HERE / "independent.py")
check = importlib.util.module_from_spec(spec)
spec.loader.exec_module(check)
from field import PolynomialRing, power

def field_conversion(raw, dimension):
    pari = PolynomialRing(raw["FIELD_POLY"])
    require = check.require
    s, t = (tuple(map(Fraction, raw[entry])) for entry in ("SQRT", "T"))
    t_powers = [power(pari, t, j) for j in range(dimension)]
    columns = t_powers + [pari.mul(s, value) for value in t_powers]
    require(len(columns) == pari.order, "PARI-to-real basis conversion has wrong degree")
    return lambda coefficients: check.solve(columns, coefficients)


def layer(direct, independent, fields):
    k=direct["k"]
    check.require(k==independent["k"], "the certified layers differ")
    names=("p_free_columns","l_free_columns","v_free_columns","w_free_columns",
           "pl_free_columns","pv_free_columns")
    for name in names:
        check.same_lattice(direct[name],independent[name])
    for name in ("e_mod_p_l_smith","w_mod_p_v_smith","e_mod_w_smith"):
        check.require(direct[name]==independent[name], f"{name} differs at layer {k}")
    indices=independent["indices"]
    order, gluing=indices["E:W"],indices["E:PL"]
    check.require(direct["indices"]==[order,gluing,gluing,order*gluing,order] and
                  indices["W:PV"]==gluing, "actual indices differ")

    raw,_=check.active_basis(fields,k)
    real=check.RealTowerRing(k, check.F)
    units,_=check.extract_bases(raw,real)
    inverse=[real.inverse(x) for x in units]
    convert=field_conversion(raw,real.degree)
    pl=independent["pl_free_columns"]
    w=independent["w_free_columns"]
    pv=independent["pv_free_columns"]
    pl_label,pv_label,bijection=check.class_map(w,pl,pv)
    rows={tuple(rep["comparison_cosets_mod2"]["E_over_PL"]):rep
          for rep in independent["mixed_representatives"]}
    positions=[]
    for item in direct["mixed_representatives"]:
        exponent,sign=item["w_free_exponents"],item["sign"]
        field_value=check.signed_unit(real,units,inverse,exponent,sign)
        ratio,_=check.ratio_and_product(real,field_value)
        r_exponent=check.apply(direct["v_free_columns"],item["ratio_free_exponents_in_v"])
        check.require(field_value==convert(item["element_polynomial_coordinates"]) and
                      ratio==convert(item["ratio_polynomial_coordinates"]) and
                      ratio==check.signed_unit(real,units,inverse,r_exponent,item["ratio_sign"]),
                      "a direct signed representative or its V ratio fails exact transport")
        we=check.integer_coordinates(w,exponent)
        label=pl_label(exponent)
        check.require(bijection[pv_label(we)]==label and
                      pl_label(item["e_mod_pl_free_representative"])==label,
                      "a direct class does not transport by the natural inclusion")
        other=rows.pop(label,None)
        check.require(other is not None,"missing or duplicate representative")
        e=item["norm_preserving_free_exponents"]
        signed=e+[item["norm_preserving_sign"]]
        normalized=check.signed_unit(real,units,inverse,e,signed[-1])
        _,norm=check.ratio_and_product(real,normalized)
        check.require(signed==other["norm_preserving_exponents_with_sign"] and
                      normalized==convert(item["norm_preserving_polynomial_coordinates"]) and
                      norm==convert(item["original_quadratic_norm_polynomial_coordinates"]),
                      "the signed norm-preserving v2 representative differs")
        check.integer_coordinates(w,e)
        check.integer_coordinates(pv,check.add(e,check.scale(exponent,-1)))
        x=check.add(exponent,check.scale(other["exponents_with_sign"][:-1],-1))
        check.integer_coordinates(pv,x)
        positions.append({"direct_exponents_with_sign":exponent+[sign],
                          "independent_exponents_with_sign":other["exponents_with_sign"],
                          "difference_in_PV":True})
    check.require(not rows and len(positions)==gluing, "direct quotient representatives are incomplete")
    return {"k":k,"lattices_compared":list(names),"exact_representative_matches":positions}


def compare(direct,independent,negative,fields):
    check.require(direct["status"]=="EXACT_FULL_UNIT_NORMS_VERIFIED" and
                  independent["status"]=="INDEPENDENT_FULL_UNIT_NORMS_VERIFIED" and
                  direct["exit_code"]==independent["exit_code"]==negative["exit_code"]==0,
                  "an input did not finish with a certified result")
    crossed=[layer(d,i,fields) for d,i in zip(direct["layers"],independent["layers"],strict=True)]
    n_pairs={(r["k"],r["n"]):r for r in negative["pairs"]}
    pairs=direct["full_unit_tate"]["finite_rows"]
    seen=set()
    for row in pairs:
        k,n,d=(row[name] for name in ("k","n","d"))
        degree=3**(n-k)
        old=n_pairs[k,n]
        check.require(d==n-k and (k,n) not in seen and
                      row["H0_full"]==old["H0"]["invariant_factors"] and
                      row["H1_full"]==sorted([*old["H1"]["invariant_factors"],degree]) and
                      prod(row["H1_full"])==degree*prod(row["H0_full"]),
                      "synthesis of the Tate groups differs from the independent negative inputs")
        seen.add((k,n))
    check.require(len(crossed)==2 and len(seen)==20,"incorrect cross-check coverage")
    return {"status":"INDEPENDENT_FULL_UNIT_NORMS_CROSSCHECKED","exit_code":0,
            "layers":crossed,"full_unit_tate_pairs_compared_to_prior_independent_negative":len(seen),
            "primary_receipt_remains_direct":True}
