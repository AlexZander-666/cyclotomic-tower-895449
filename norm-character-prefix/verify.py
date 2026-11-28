#!/usr/bin/env python3
"""Replay the two finite-field constructions and the exact ordered prefixes."""
from argparse import ArgumentParser
import csv
from hashlib import sha256
import json
from pathlib import Path
import sys

HERE=Path(__file__).resolve().parent
DATA=HERE/"data"
sys.path.insert(0,str(HERE))
import finite_field
import polynomial
sys.path.pop(0)
LIMIT=37691


def record_read(name):
    return json.loads((DATA/name).read_text())


def json_form(value):
    return json.loads(json.dumps(value))


def match(left,right):
    assert left["s"]==right["s"] and left["layer"]==right["evaluated_layer"]
    for key in ("last_split_layer","roots","minus_t_nonsquare_bits"):
        assert left[key]==right[key], (left["s"],key)
    assert left["missing_constituents"]==list(right["missing_components"])


def replay(out):
    out.mkdir(parents=True,exist_ok=False)
    direct=record_read("direct-finite.json")
    independent=record_read("independent-finite.json")
    assert direct["checked_through_inclusive"]==LIMIT
    trial=[p for p in range(7,LIMIT+1,4) if p%27 in (1,26) and polynomial.is_prime(p)]
    sieve=[p for p in finite_field.primes(LIMIT) if finite_field.exact_a(p)>=2]
    assert trial==sieve and len(trial)==226
    prefix=[]
    orbit_rows=[]
    for p in trial:
        a=polynomial.last_split_layer(p)
        assert a==finite_field.exact_a(p)
        a_row=polynomial.inspect(p,2,a)
        b_row=finite_field.row(p,2)
        match(a_row,b_row)
        prefix.append(a_row)
        orbit_rows.append(b_row)
    assert prefix==direct["prefix"]
    first=next(row for row in prefix if row["missing_phi9"])
    exact_prefix=[row for row in prefix if row["last_split_layer"]==2]
    exact=next(row for row in exact_prefix if row["missing_phi9"])
    assert (first["s"],first["last_split_layer"],prefix.index(first)+1)==(6967,3,55)
    assert (exact["s"],exact["last_split_layer"],exact_prefix.index(exact)+1)==(37691,2,146)
    assert (first["s"],exact["s"])==(direct["first_any_a_ge2"],direct["first_exact_a2"])
    assert len(exact_prefix)==146 and json_form(orbit_rows[:55])==independent["H2_prefix_through_first_phi9"]

    examples=[]
    for witness, lab in zip((first,exact),("first_phi9_top_layer","first_exact_a2_phi9"),strict=True):
        p=witness["s"]
        depth=witness["last_split_layer"]
        layers=[polynomial.inspect(p,k,depth) for k in range(depth+1)]
        independent_layers=[finite_field.row(p,k) for k in range(depth+1)]
        for a,b in zip(layers,independent_layers,strict=True):
            match(a,b)
        assert json_form(independent_layers[-1])==independent[lab]
        norms=[polynomial.norm_restriction(high,low) for low,high in zip(layers[:-1],layers[1:],strict=True)]
        examples.append({"s":p,"full_split_layers":layers,"relative_norm_character_checks":norms})
    assert examples==direct["minimal_examples"]

    finite_models=polynomial.probability_models()
    orbit_counts=json_form(finite_field.exact_counts())
    assert finite_models==direct["finite_kummer_hyperplane_models"]
    assert orbit_counts==independent["finite_orbits"]
    for model in finite_models:
        depth=model["depth"]
        for row in orbit_counts[depth]["masks"]:
            mask="".join("0" if j in row["missing"] else "1" for j in range(1,depth+1))
            value=model["presence_masks_order_j_ascending"][mask]
            assert (value["count"],value["fraction"])==(row["weighted_element_count"],row["finite_fraction"])

    altered=first["minus_t_nonsquare_bits"].copy()
    altered[0]^=1
    altered[1]^=1
    assert sum(altered)%2==0
    assert finite_field.missing_components(altered)!=tuple(first["missing_constituents"])
    assert [piece["j"] for piece in polynomial.blocks(altered,2) if piece["missing"]]==list(
        finite_field.missing_components(altered))
    assert 2 not in finite_field.missing_components(altered)

    with (out/"prefix.csv").open("x",newline="") as handle:
        writer=csv.writer(handle,lineterminator="\n")
        writer.writerow(("prime","last_split_layer","layer_two_missing_conductor_exponents"))
        for row in prefix:
            writer.writerow((row["s"],row["last_split_layer"],";".join(map(str,row["missing_constituents"]))))
    receipt={"status":"CONDUCTOR_NINE_PREFIX_AND_FINITE_MODEL_REPRODUCED","exit_code":0,
             "prefix_limit_inclusive":LIMIT,"primes_checked_by_both_algorithms":len(prefix),
             "exact_depth_two_primes":len(exact_prefix),
             "first_depth_at_least_two":first["s"],"first_exact_depth_two":exact["s"],
             "first_ordinal":prefix.index(first)+1,"first_exact_depth_two_ordinal":exact_prefix.index(exact)+1,
             "finite_orbit_counts":orbit_counts,
             "parity_preserving_residue_control_rejected":True,
             "scope":"Exact local character arithmetic in the stated two ordered prime families.",
             "inputs":{name:sha256((DATA/name).read_bytes()).hexdigest() for name in
                       ("direct-finite.json","independent-finite.json","provenance.json")}}
    (out/"receipt.json").write_text(json.dumps(receipt,indent=2,sort_keys=True)+"\n")
    print(receipt["status"])


if __name__=="__main__":
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path,required=True,help="A new output directory")
    replay(parser.parse_args().output)
