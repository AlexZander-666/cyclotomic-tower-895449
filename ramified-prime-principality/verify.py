#!/usr/bin/env python3
"""Cross-replay the independent dyadic screen and the certified cubic ideals."""
from argparse import ArgumentParser
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import sys

HERE=Path(__file__).resolve().parent
DATA=HERE/"data"
sys.path.insert(0,str(HERE))
from screen import B, ONE, character, dyadic_coordinate, evaluate, gamma, mul, norm, signature
sys.path.pop(0)


def digest(raw):
    return sha256(raw).hexdigest()


def replay(out,gp):
    out.mkdir(parents=True,exist_ok=False)
    subprocess.run([sys.executable,"-I","-B","-S",HERE/"screen.py","--output",out/"screen.json"],check=True)
    raw=(out/"screen.json").read_bytes()
    reference=(DATA/"screen.json").read_bytes()
    assert raw==reference
    data=json.loads(raw)
    provenance=json.loads((DATA/"provenance.json").read_text())
    assert digest(raw)==provenance["independent_screen_sha256"]
    frozen=(DATA/"cubic.stdout").read_bytes()
    assert digest(frozen)==provenance["cubic_gp_stdout_sha256"]
    dyadic_raw=(DATA/"dyadic.json").read_bytes()
    assert digest(dyadic_raw)==provenance["dyadic_regression_sha256"]
    dyadic=json.loads(dyadic_raw)
    assert dyadic["receipt_sha256"]==provenance["phase1_screen_sha256"]
    assert dyadic["b_orbit_parameters"]==data["dyadic"]["b_orbit_coordinates"]
    assert dyadic["trace_zero_annihilator"]==[[0,0,0],[1,0,0]] and dyadic["pairing_1_1"]==1

    rows=data["rows"]
    assert len(rows)==853 and data["eligible_count"]==853
    program=("parameters=["+",".join(str(r["s"]) for r in rows)+"];\n").encode()+(HERE/"cubic.gp").read_bytes()
    assert digest(program)==provenance["cubic_gp_input_sha256"]
    if gp:
        with (out/"cubic.stdout").open("xb") as stdout,(out/"cubic.stderr").open("xb") as stderr:
            done=subprocess.run([gp,"-q","-f","-s","128M"],input=program,stdout=stdout,stderr=stderr,timeout=60)
        assert done.returncode==0 and (out/"cubic.stderr").read_bytes()==b""
        assert (out/"cubic.stdout").read_bytes()==frozen

    lines=frozen.decode("ascii").splitlines()
    assert lines[0]=="VERSION|[2, 15, 4]" and lines[-1]=="CUBIC_PRINCIPAL_GENERATORS_VERIFIED"
    prefix,cert=lines[1].split("|",1)
    assert prefix=="CERTIFIED_BASE_POLY_UNITS"
    h, polynomial, fundamental, integral_basis=json.loads(cert)
    assert h==1 and polynomial==[1,-3,0,1]
    assert integral_basis[:2]==[[1,0,0],[0,1,0]] and integral_basis[2][2]==1
    assert fundamental==[[0,-1,0],[-2,1,1]]
    choices=(ONE,B,gamma(B),gamma(gamma(B)))
    signatures={signature(u):u for u in choices}
    normalized={r["s"]:r for r in dyadic["totally_positive_normalizations"]}
    for row,line in zip(rows,lines[2:-1],strict=True):
        label, text = line.split("|",1)
        assert label=="ROW"
        p,roots,*ideal=json.loads(text)
        assert p==row["s"] and roots==row["roots_in_gamma_order"]
        if not ideal:
            assert "prescreen" not in row and p not in normalized
            continue
        assert "prescreen" in row
        pi,hnf,residues=ideal
        pos=roots[0]
        basis_values=[evaluate(u,pos,p) for u in integral_basis]
        assert hnf==[[p,0,0],[(-basis_values[1])%p,1,0],[(-basis_values[2])%p,0,1]]
        assert norm(*pi)==p and [evaluate(pi,r,p) for r in roots]==residues
        assert residues[0]==0 and all(residues[1:])
        characters=[character(a,p) for a in residues[1:]]
        assert characters==row["prescreen"]["other_root_characters"]
        assert characters[0]*characters[1]==-1
        actual=normalized[p]
        signs=signature(pi)
        u=signatures[signs]
        positive=mul(pi,u)
        assert list(signs)==actual["signs_before_normalization"]
        assert list(u)==actual["normalizing_unit"] and list(positive)==actual["totally_positive_generator"]
        assert signature(positive)==(1,1,1) and norm(*positive)==p
        assert dyadic_coordinate(positive)==dyadic_coordinate(gamma(positive))==ONE
        assert list(ONE)==actual["dyadic_parameter"]
    assert len(normalized)==data["all_b_square_count"]==208
    assert not data["two_sign_survivors"] and not data["three_sign_survivors"]
    assert data["dyadic"]["mod2_norm_form_pairs"]==64
    assert data["ideal_controls"]["principal_control_s19"]["absolute_norm"]==19
    assert data["ideal_controls"]["nonprincipal_certificate_s71"]["class_exact_order"]==2

    receipt={"status":"RAMIFIED_PRIME_AND_DYADIC_CERTIFICATE_REPRODUCED","exit_code":0,
             "eligible_split_primes":len(rows),"exact_dyadic_generators":len(normalized),
             "mod2_unit_norm_form_pairs":data["dyadic"]["mod2_norm_form_pairs"],
             "principal_control_prime":19,"nonprincipal_control_prime":71,
             "scope":"Independent cubic and dyadic finite arithmetic. The general first-layer statement follows from the accompanying reciprocity argument.",
             "certificate_inputs":provenance,"cubic_pari_transcript_regenerated":bool(gp)}
    (out/"receipt.json").write_text(json.dumps(receipt,indent=2,sort_keys=True)+"\n")
    print(receipt["status"])


if __name__=="__main__":
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path,required=True,help="A new output directory")
    parser.add_argument("--gp",help="Optional PARI/GP 2.15.4 executable")
    args=parser.parse_args()
    gp=args.gp
    if gp and "/" in gp:
        gp=str(Path(gp).resolve())
    replay(args.output.resolve(),gp)
