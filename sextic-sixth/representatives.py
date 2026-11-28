#!/usr/bin/env python3
"""Verify every sextic standard ideal as an exact HNF product."""

import argparse
from collections import Counter
import csv
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
import re
import runpy
import subprocess

HERE = Path(__file__).resolve().parent
PREPARE = runpy.run_path(str(HERE / "prepare.py"))
BRIDGE, PACKAGE, require = (PREPARE[key] for key in ("BRIDGE", "PACKAGE", "require"))

SOURCE_CSV = PACKAGE / "sextic-fifth/representatives.csv"
COUNTS = {1: 1, 3: 8, 4: 72, 5: 162, 6: 486}


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def old_rows(path):
    with path.open(newline="") as handle:
        records = list(csv.DictReader(handle))
    rows = {tuple(int(row[key]) for key in ("x", "y", "z")): row for row in records}
    require(len(records) == len(rows) == 243, "previous table contains duplicates or missing rows")
    expected = set(product(range(0, 27, 3), range(9), range(3)))
    require(set(rows) == expected, "previous kernel is not exactly x = 0 modulo 3")
    return rows


def verify(out, previous, gp):
    require(previous["status"] == "PORTABLE_SEXTIC_FIFTH_GENERATOR_CHECKED"
            and previous["exit_code"] == 0
            and previous["representative_table_sha256"] == digest(SOURCE_CSV),
            "previous replay does not verify the frozen standard rows")
    out.mkdir(parents=True, exist_ok=True)
    require(not any(out.iterdir()), "use a fresh output directory")
    require(digest(BRIDGE) == "ca4b20c7f1fe69c48fe57ba785d395f4af67e0e5e1d8c6b850fcdc9e8fef8ede",
            "frozen degree-six ideal input changed")
    header = "\n".join(line for line in BRIDGE.read_text().splitlines()
                       if line.startswith(("default(", "Q=", "S=", "Z=", "B="))) + "\n"
    gp_source = header + """
NF=nfinit(Q);
if(S^2!=895449 || Z^3-3*Z+1!=0,error("wrong sextic basis"));
SH(I)=idealhnf(NF,I);
SM(I,J)=SH(idealmul(NF,I,J));
SS=vector(3,i,vector([27,9,3][i],j,SH(idealpow(NF,B[i],j-1))));
SW(a,b,c)=SM(SS[1][a+1],SM(SS[2][b+1],SS[3][c+1]));
ST=0;
for(i=1,6,my(v=Mod(nfgaloisconj(NF)[i],Q));if(subst(lift(S),x,v)==-S && subst(lift(Z),x,v)==Z,ST=lift(v)));
if(ST==0,error("tau direction"));
Stau(I)=SH(nfgaloisapply(NF,ST,I));
{
for(a=0,26,for(b=0,8,for(c=0,2,
  my(j=a%3,I=SW(a,b,c),old=SW(a-j,b,c),corr=SS[1][j+1]);
  if(SM(corr,old)!=I,error("standard HNF equality"));
  if(j>0 && SM(Stau(corr),old)==I,error("wrong-direction control accepted"));
  print("ROW|",[a,b,c,j,a-j,b,c], "|", matdet(I))
)));
}
print("ALL_SEXTIC_STANDARD_IDEALS_EXACT");
quit(0);
"""
    gp_path, stdout, stderr = (out / name for name in ("representatives.gp", "gp.stdout", "gp.stderr"))
    gp_path.write_text(gp_source)
    with gp_path.open("rb") as source, stdout.open("xb") as log, stderr.open("xb") as err:
        result = subprocess.run([gp, "-q", "-f", "-s", "512M"], stdin=source,
                                stdout=log, stderr=err, check=False, timeout=120)
    lines = stdout.read_text().splitlines()
    require(result.returncode == 0 and not stderr.stat().st_size and lines[-1:] == ["ALL_SEXTIC_STANDARD_IDEALS_EXACT"],
            "exact standard-ideal replay failed")
    previous_rows = old_rows(SOURCE_CSV)
    expected_rows = list(product(range(27), range(9), range(3)))
    seen, counts = [], Counter()
    norm_bases = [269, 33792587, 1621043]
    output_csv = out / "representatives.csv"
    with output_csv.open("x", newline="") as handle:
        writer = csv.writer(handle, lineterminator="\n")
        writer.writerow(("x","y","z","source_x","source_y","source_z","pow_G6","first_layer",
                         "least_degree","pow_I","pow_Q","pow_J","pow_P","theta_Q","theta_P",
                         "carry_beta1","carry_beta2","minimal_pow_H3","minimal_pow_J",
                         "minimal_theta_H3","minimal_carry_beta1","minimal_carry_beta2"))
        tail_fields = list(next(iter(previous_rows.values())).keys())[6:]
        for line in lines:
            if not line.startswith("ROW|"):
                continue
            matched = re.fullmatch(r"ROW\|(\[[^\]]*\])\|([1-9][0-9]*)", line)
            require(matched is not None, "malformed HNF row")
            x,y,z,j,sx,sy,sz = json.loads(matched[1])
            require((sx,sy,sz,j) == (x-x%3,y,z,x%3), "wrong standard ideal decomposition")
            norm = norm_bases[0]**x * norm_bases[1]**y * norm_bases[2]**z
            require(int(matched[2]) == norm, "HNF determinant differs from ideal norm")
            source = previous_rows[sx,sy,sz]
            layer = 6 if j else int(source["first_layer"])
            degree = 2*3**6 if j else int(source["least_degree"])
            require(degree == (1 if layer == 1 else 2*3**layer), "wrong least-degree value")
            seen.append((x,y,z))
            counts[layer] += 1
            tail = [source[field] for field in tail_fields]
            if j:
                tail[-5:] = [""]*5
            writer.writerow([x,y,z,sx,sy,sz,j,layer,degree,*tail])
    require(seen == expected_rows and counts == COUNTS, "all 729 ordered rows did not pass")
    packet = {
        "status": "SEXTIC_STANDARD_HNFS_CHECKED",
        "exit_code": 0,
        "scope": "exact identities and prior minimal degrees; 486 new minimal degrees require the F6 oriented generator",
        "source_sha256": digest(Path(__file__)),
        "input_hashes": {"low_bridge": digest(BRIDGE), "old_table": digest(SOURCE_CSV)},
        "checked_standard_ideal_hnfs": len(seen),
        "new_hnfs": 486,
        "conjugate_replacements_rejected": 486,
        "expected_if_oriented_G_certified": dict(sorted(counts.items())),
        "new_degree_if_oriented_G_certified": 1458,
        "files": {p.name: digest(p) for p in (gp_path,stdout,stderr,output_csv)},
    }
    print(packet["status"], flush=True)
    return packet


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--previous", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--gp",default="gp")
    args = parser.parse_args()
    previous = json.loads(args.previous.read_text())
    report = verify(args.output, previous, args.gp)
    report["prior_replay_receipt_sha256"] = digest(args.previous)
    with (args.output / "receipt.json").open("x") as handle:
        json.dump(report, handle, sort_keys=True, indent=2)
        handle.write("\n")


if __name__ == "__main__":
    main()
