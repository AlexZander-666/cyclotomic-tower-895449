"""Audit the integral negative-unit lattices at k=0,1 in independent coordinates."""

import gzip
from hashlib import sha256
import json
from pathlib import Path
import sys

sys.path.insert(0,str(Path(__file__).resolve().parent))
from exponents import exact_exponents, rebuild
from field import RealTowerRing, extract_bases, extract_gauss, require, scale
from lattice import integer_coordinates, norm_one_lattice, quotients, smith

HERE=Path(__file__).resolve().parent
PERIOD=HERE.parents[1]/"period-units/data"
PINNED_FIELDS=[
    "4e6e1b82faea65498d6c30d0b36a6c9985a18a6a3f5768167a73c5a83ccbb09a",
    "2941491fad2488acfa10244ca8aaa057eea313cf700a7470ea7f5890841b1280",
]
PINNED_GAUSS=[
    "aadb737c07930bef9c7c1e92ae2f2ab47df1aea2953279ec3e8b4cf4aeb86a3e",
    "a5ec7bc442d8a647910b78476866a73bc71cc4331bde81aa010feda64c39054b",
]
F=895449


def read_frozen(path,pin):
    raw=path.read_bytes()
    digest=sha256(raw).hexdigest()
    require(digest==pin, f"changed input {path}")
    return raw,{"sha256":digest,"bytes":len(raw)}


def active_basis(path,layer):
    fields, record=read_frozen(path/f"layer{layer}.stdout",PINNED_FIELDS[layer])
    require((path/f"layer{layer}.exit").read_text().strip()=="0", "PARI did not exit successfully")
    lines=fields.decode().splitlines()
    require(lines[-1]=="CERTIFIED_BNF_AND_UNITS", "missing BNF or unit-basis certificate")
    parsed={}
    for line in lines[:-1]:
        name,value=line.split("|",1)
        require(name not in parsed, "duplicate PARI field")
        parsed[name]=json.loads(value)
    return parsed,record


def nontrivial(values):
    return [value for value in values if value!=1]


def describe(k, fields):
    raw, field_record=active_basis(fields,k)
    gauss_raw, gauss_record=read_frozen(PERIOD/f"n{k}.json.gz",PINNED_GAUSS[k])
    gauss=json.loads(gzip.decompress(gauss_raw))
    real=RealTowerRing(k,F)
    units, integer_basis=extract_bases(raw,real)
    inverses=[real.inverse(u) for u in units]
    orbit=extract_gauss(k,gauss,real)
    for value in units+inverses+orbit:
        integer_coordinates(integer_basis,value)
    require(all(real.mul(v,w)==real.one for v,w in zip(units,inverses)), "incorrect basis inverses")
    # At k=1 the nontrivial character conductors are f,9,9,9q,9q.
    require(raw["PARI_VERSION"]==[2,15,4] and raw["CLASS_NUMBER"]==[27,729][k] and
            raw["DISCRIMINANT"]==F**real.degree*(3**6 if k else 1),
            "frozen field arithmetic disagrees")

    targets=[real.tau(u) for u in units]+[real.gamma(u) for u in units]+orbit
    solutions,precision=exact_exponents(real,units,inverses,targets,len(orbit))
    rank=len(units)
    tau,gamma,d=solutions[:rank],solutions[rank:2*rank],solutions[2*rank:]
    tau_cols,tau_signs=zip(*tau)
    gamma_cols,gamma_signs=zip(*gamma)
    l_basis,lifted=norm_one_lattice(tau_cols,tau_signs)
    require(len(l_basis)==real.degree, "norm-one lattice rank differs")
    l_units=[rebuild(real,units,inverses,v) for v in l_basis]
    require(all(real.mul(u,real.tau(u))==real.one for u in l_units), "basis is outside the exact relative norm-one group")
    q=quotients(l_basis,[tuple(x) for x,_ in d])
    for key in ("l_mod_d_smith","l_mod_v_smith","v_mod_d_smith"):
        q[key]=nontrivial(q[key])
    require(q["indices"]==([27,27,1] if k==0 else [729,729,1]), "integral quotient or saturation differs")
    v_units=[rebuild(real,units,inverses,v) for v in q["v_free_columns"]]
    require(all(real.mul(u,real.tau(u))==real.one for u in v_units), "saturated basis is outside the norm-one group")
    # To omit -1, keep the signs as actual rows and impose the relation 2e_torsion.
    omit=[col+(sign,) for col,(_,sign) in zip(q["d_in_l_columns"],d)] + [(0,)*len(l_basis)+(2,)]
    omit_factors,omit_minors=smith(omit,len(l_basis)+1)
    require(omit_minors[-1]==2*q["indices"][0], "missing torsion did not double the index")
    require(real.tau(scale(real.one,-1))==scale(real.one,-1) and
            real.mul(scale(real.one,-1),scale(real.one,-1))==real.one, "wrong torsion action")

    # An inverse is a different exact generator, and the two order-3 directions
    # have the same Smith invariants but different actual coordinates.
    reversed_orbit=[orbit[0],*reversed(orbit[1:])]
    require(len(set(orbit))==len(orbit) and (not k or orbit[1]!=reversed_orbit[1]),
            "wrong orientation would be invisible on the actual orbit")
    if not k:
        require(d==[([27],1)], "quadratic explicit sign not recovered")
    return {
        "k":k,"pari_log":field_record,"gauss_input":gauss_record,"logarithm_digits_for_proposal_only":precision,
        "class_number":raw["CLASS_NUMBER"],"field_discriminant":raw["DISCRIMINANT"],
        "tau_free_columns":tau_cols,"tau_sign_row":tau_signs,
        "gamma_free_columns":gamma_cols,"gamma_sign_row":gamma_signs,
        "d_unit_exponents_and_sign":[exponents+[sign] for exponents,sign in d],
        "l_free_columns":l_basis,"l_with_parity_auxiliary_columns":lifted,
        "omit_minus_one_index":omit_minors[-1],"omit_minus_one_factors":nontrivial(omit_factors),
        "negative_controls":{"inverse_has_different_exact_coordinates": True,
            "inverse_gamma_on_sextic_orbit_rejected": bool(k),
            "omit_minus_one_changes_integral_quotient": True},
        "exact_power_reconstructions":len(solutions),
        "basis_order":"free coordinates in the ordered PARI basis; sign is a separate exponent of -1",
        **q
    },orbit


def same_lattice(given,independent):
    require(len(given)==len(independent),"lattice ranks differ")
    for basis,target in ((independent,given),(given,independent)):
        for column in target:
            integer_coordinates(basis,column)


def check_direct(direct,layers):
    require(direct["status"]=="EXACT_INTEGRAL_UNIVERSAL_NORMS_VERIFIED" and direct["exit_code"]==0
            and direct["f"]==F and len(direct["layers"])==len(layers), "direct certificate not successful")
    matches=[]
    for a,b in zip(direct["layers"],layers,strict=True):
        keys=("k","indices","l_mod_d_smith","l_mod_v_smith","v_mod_d_smith","tau_free_columns",
              "tau_sign_row","gamma_free_columns","gamma_sign_row")
        # Compare arrays in one serialization convention after losing tuple wrappers.
        comparison=json.loads(json.dumps(b))
        require(all(a[key]==comparison[key] for key in keys) and
                a["u_orbit_fundamental_exponent_columns_with_sign"]==b["d_unit_exponents_and_sign"] and
                a["omit_minus_one_negative_control_index"]==b["omit_minus_one_index"] and
                a["omit_minus_one_negative_control_smith"]==b["omit_minus_one_factors"],
                f"direct and independent exact values differ at layer {b['k']}")
        d_columns=[col[:-1] for col in b["d_unit_exponents_and_sign"]]
        same_lattice(a["l_free_columns"],b["l_free_columns"])
        same_lattice(a["d_hnf_exponent_columns"],d_columns)
        same_lattice(a["v_hnf_exponent_columns"],b["v_free_columns"])
        matches.append({"k":b["k"],"full_lattice_bidirectional_inclusions":["L","D","V"],
                "exact_signed_actions_matched":["tau","gamma"],"ordered_oriented_gauss_powers_matched":True})
    return matches


def verify(fields,direct_path,tate_path):
    low, low_orbit=describe(0,fields)
    sextic, sextic_orbit=describe(1,fields)
    real=RealTowerRing(1,F)
    norm=real.one
    for u in sextic_orbit:
        norm=real.mul(norm,u)
    a,b=low_orbit[0]
    embedded=(a,0,0,b,0,0)
    require(norm==real.tau(embedded) and norm!=embedded, "signed downward Gauss norm does not equal inverse")
    tate_raw=tate_path.read_bytes()
    tate=json.loads(tate_raw)
    tate_record={"sha256":sha256(tate_raw).hexdigest(),"bytes":len(tate_raw)}
    require(tate["status"]=="PORTABLE_TATE_DESCENT_CHECKED" and tate["exit_code"]==0,"Tate replay did not succeed")
    stops=tate["checked"]["first_zero_norm"]
    require(stops["0"]==5 and stops["1"]==6, "two exact early zero-norm cutoffs differ")
    direct_raw=direct_path.read_bytes()
    direct_record={"sha256":sha256(direct_raw).hexdigest(),"bytes":len(direct_raw)}
    comparisons=check_direct(json.loads(direct_raw),[low,sextic])
    return {"status":"INDEPENDENT_INTEGRAL_UNIVERSAL_NORMS_VERIFIED","exit_code":0,"f":F,
            "layers":[low,sextic],"direct_comparisons":comparisons,"direct":direct_record,
            "signed_relative_norm_k1_to_k0":"U_0 inverse; equality in rational t,s coordinates",
            "first_stable_norm_top":{"0":stops["0"],"1":stops["1"]},
            "prime_to_3_saturation_indices":[low["indices"][-1],sextic["indices"][-1]],
            "certified_tate":tate_record,
            "exact_scope":"integral L/D and V/D for k=0,1; stable Tate theorem identifies V with prime-to-3 saturation",
            "relative_odd_degree_preserves_minus_one":True}
