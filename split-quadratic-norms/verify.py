#!/usr/bin/env python3
"""Rebuild the split-prime norm certificate from its portable inputs."""
from argparse import ArgumentParser
from hashlib import sha256
import csv
import json
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
DATA = HERE / "data"
sys.path.insert(0, str(HERE))
from layers import close_family, rank_lowering_control
from local_signs import write_outputs
from sextic import check, prime_rows, square_bit
sys.path.pop(0)


def digest(raw):
    return sha256(raw).hexdigest()


def parse_transcript(raw):
    lines = raw.decode("ascii").splitlines()
    assert lines[-1] == "SPLIT_QUADRATIC_NORM_UNITS_CERTIFIED"
    data = {}
    for line in lines[:-1]:
        name, value = line.split("|", 1)
        assert name.lower() not in data
        data[name.lower()] = json.loads(value)
    return data


def verify_sextic(out, gp, provenance):
    field_program = (HERE/"norms.gp").read_bytes()
    primes = dict(prime_rows())
    assert len(primes) == 29 and set(map(str, primes)) == set(provenance["phase1_gp_stdout_sha256"])
    if gp:
        (out/"gp").mkdir()
    rows = {}
    for s, roots in primes.items():
        name = str(s)
        frozen = (DATA/"gp"/f"{s}.stdout").read_bytes()
        assert digest(frozen) == provenance["phase1_gp_stdout_sha256"][name]
        gp_input = f"s={s};\n".encode()+field_program
        row = check(s, roots, parse_transcript(frozen))
        if gp:
            log = (out/"gp"/f"{s}.stdout")
            error = log.with_suffix(".stderr")
            with log.open("xb") as stdout, error.open("xb") as stderr:
                completed = subprocess.run([gp,"-q","-f","-s","128M"], input=gp_input, stdout=stdout,
                                           stderr=stderr, timeout=60, check=False)
            assert completed.returncode == 0 and not error.stat().st_size
            assert log.read_bytes() == frozen, f"Certified transcript differs at s={s}"
        rows[name] = {**row, "status":"EXACT","exit_code":0,
                      "sha256":{"input.gp":digest(gp_input),"stdout":digest(frozen),
                                "stderr":digest(b""),"exit":digest(b"0\n")}}
    return {"status":"NO_DEFECT_IN_CERTIFIED_RANGE","exit_code":0,
            "eligible_primes":list(primes),"prime_range_inclusive":[3,1000],
            "rows":rows,"uncertified_primes":[],"unattempted_primes":[],
            "preferred_all_three_b_square":[s for s in primes if all(square_bit(-r,s)==0 for r in primes[s])]}


def verify(out, gp):
    out.mkdir(parents=True,exist_ok=False)
    write_outputs(out/"local")
    for filename in ("finite-signs.json","prime-scan.csv"):
        assert (out/"local"/filename).read_bytes() == (DATA/filename).read_bytes()
    raw_local = (out/"local/finite-signs.json").read_bytes()
    local = json.loads(raw_local)
    provenance = json.loads((DATA/"frozen-inputs.json").read_text())
    assert digest(raw_local) == provenance["local_signs_sha256"]
    frozen = json.loads((DATA/"all-layers.json").read_text())
    assert frozen["exit_code"] == 0 and frozen["prime_count"] == 29
    assert frozen["status"] == "ALL_LAYER_SPLIT_QUADRATIC_NORM_INDICES_VERIFIED"
    assert frozen["inputs"]["sextic_units"]["sha256"] == provenance["phase1_output_sha256"]
    assert frozen["inputs"]["finite_signs"]["sha256"] == digest(raw_local)

    direct = verify_sextic(out, gp, provenance)
    rows = close_family(local, direct)
    control = rank_lowering_control(local, direct)
    assert rows == frozen["rows"] and control == frozen["negative_control"]
    indices = out/"indices.csv"
    with indices.open("x", newline="") as handle:
        writer=csv.writer(handle,lineterminator="\n")
        writer.writerow(("s","a","first_stable_layer","dim_D_equals_A","dim_B"))
        for row in rows:
            writer.writerow((row["s"],row["last_complete_split_layer_a"],
                             row["first_stable_layer"],row["all_layers"]["dimension_D_equals_A"],0))
    assert indices.read_bytes() == (DATA/"indices.csv").read_bytes()
    result = {
        "status":"SPLIT_QUADRATIC_NORM_CERTIFICATE_REPRODUCED","exit_code":0,"primes":len(rows),
        "gp_transcripts_checked":len(rows),"gp_transcripts_regenerated":len(rows) if gp else 0,
        "local_finite_data_sha256":digest(raw_local),
        "all_layer_certificate_sha256":digest((DATA/"all-layers.json").read_bytes()),
        "all_layer_index_csv_sha256":digest(indices.read_bytes()),
        "negative_control":control,
        "scope":"Horizontal norm indices for the 29 listed primes at every finite layer, using the stated cutoff proof.",
    }
    (out/"receipt.json").write_text(json.dumps(result,indent=2,sort_keys=True)+"\n")
    print(result["status"])


if __name__ == "__main__":
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path,required=True,help="A new output directory")
    parser.add_argument("--gp",help="Optional PARI/GP 2.15.4 executable for full certification replay")
    args=parser.parse_args()
    gp=args.gp
    if gp and "/" in gp:
        gp=str(Path(gp).resolve())
    verify(args.output.resolve(),gp)
