#!/usr/bin/env python3
"""Replay the full integral norm lattice, positive direction and gluing."""

import argparse
from hashlib import sha256
import json
from pathlib import Path
import runpy
import subprocess
import sys

HERE=Path(__file__).resolve().parent
PACKAGE=HERE.parent


def sha(path):
    return sha256(path.read_bytes()).hexdigest()


def require(ok,message):
    if not ok:
        raise ValueError(message)


def read(path):
    return json.loads(path.read_bytes())


def write(path,data):
    with path.open("x") as handle:
        json.dump(data,handle,sort_keys=True,indent=2)
        handle.write("\n")


def check_upstream(out):
    receipt=read(out/"receipt.json")
    require(receipt["status"]=="PORTABLE_INTEGRAL_UNIVERSAL_NORMS_CHECKED" and receipt["exit_code"]==0
            and receipt["indices"]==[[27,27,1],[729,729,1]]
            and receipt["threshold"]["least_gap_at_every_base"]==5
            and receipt["threshold"]["all_bases_last_index"]==3,
            "previous integral certification did not pass")
    source=read(HERE/"upstream.json")
    require(source["tag"]=="v1.17.0" and source["archive_sha256"]==
            "e70803aba26fbbd1ea56be2c180cde736ef8bb8b635043716b06d05f8a743afa"
            and all(sha(PACKAGE/path)==digest for path,digest in source["source_sha256"].items()),
            "the v1.17.0 source bytes changed")
    components={key:out/key for key in ("lattice-direct.json","lattice-independent.json")}
    require(all(sha(path)==receipt["generated_sha256"][key] for key,path in components.items()),
            "previous lattice data changed after certification")
    return receipt,source


def arithmetic(out,old,gp):
    receipt,source=check_upstream(old)
    fields=old
    earlier=read(old/"lattice-direct.json")
    signed=read(old/"lattice-independent.json")
    negative=read(old/"tate/unit-tate.json")
    independent_neg=read(old/"tate/ordinary-class-comparison.json")
    require(negative["status"]=="EXACT_TATE_DESCENT_COMPUTED" and negative["exit_code"]==0
            and independent_neg["status"]=="INDEPENDENT_TATE_DESCENT_CHECKED" and independent_neg["exit_code"]==0,
            "expected genuine preceding Tate computations")
    positive_path=out/"positive.json"
    runpy.run_path(str(HERE/"positive.py"))["main"](out)
    positive=read(positive_path)
    require(positive["status"]=="EXACT_POSITIVE_NORMS_AND_AUGMENTATION_VERIFIED" and positive["exit_code"]==0
            and [row["residue"]["rho_log_rank_mod3"] for row in positive["layers"]]==[0,2,8,26,80],
            "wrong positive circular residues")
    assembly=runpy.run_path(str(HERE/"assemble.py"))
    layers=[assembly["layer"](out,x,k,gp) for k,x in enumerate(earlier["layers"])]
    direct={"status":"EXACT_FULL_UNIT_NORMS_VERIFIED","exit_code":0,"f":895449,"layers":layers,
            "positive_cyclotomic_certificate":positive,
            "full_unit_tate":assembly["all_tate"](positive,negative)}
    peer=runpy.run_path(str(HERE/"independent.py"))["verify"](fields,signed,earlier)
    direct_path=out/"full-direct.json"
    peer_path=out/"full-independent.json"
    write(direct_path,direct)
    write(peer_path,peer)
    cross=runpy.run_path(str(HERE/"compare.py"))["compare"](read(direct_path),read(peer_path),independent_neg,fields)
    require(cross["status"]=="INDEPENDENT_FULL_UNIT_NORMS_CROSSCHECKED" and cross["exit_code"]==0
            and cross["full_unit_tate_pairs_compared_to_prior_independent_negative"]==20,
            "independent full-lattice cross-check failed")
    checked_path=out/"cross-check.json"
    write(checked_path,cross)
    packet={"status":"PORTABLE_FULL_UNIT_NORMS_CHECKED","exit_code":0,"field_discriminant":895449,
            "indices_order":["[E:W]","[E:PL]","[W:PV]","[E:PV]","[PL:PV]"],
            "indices":[x["indices"] for x in layers],
            "positive_rank_checks":[x["residue"]["rho_log_rank_mod3"] for x in positive["layers"]],
            "mixed_representatives":[len(x["mixed_representatives"]) for x in layers],
            "full_tate_case_count":cross["full_unit_tate_pairs_compared_to_prior_independent_negative"],
            "full_norm_threshold":receipt["threshold"],"previous_release":source,
            "upstream_replay_sha256":sha(old/"receipt.json"),
            "source_sha256":{p.name:sha(p) for p in sorted(HERE.iterdir()) if p.suffix in {".py",".gp",".json"}},
            "generated_sha256":{p.name:sha(p) for p in (direct_path,peer_path,positive_path,checked_path)}}
    write(out/"receipt.json",packet)
    print(packet["status"],flush=True)


def main():
    if hasattr(sys,"set_int_max_str_digits"):
        sys.set_int_max_str_digits(0)
    require(__debug__,"enable assertions for the preceding certificates")
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--output",type=Path,required=True)
    cli.add_argument("--gp",default="gp")
    cli.add_argument("--cc",default="cc")
    cli.add_argument("--flint-flags",default="-lflint -lgmp")
    cli.add_argument("--mpfr-include",action="append",default=[])
    cli.add_argument("--mpfr-lib",default="-lmpfr")
    args=cli.parse_args()
    out=args.output.resolve()
    out.mkdir(parents=True,exist_ok=True)
    require(not any(out.iterdir()),"use a fresh output directory")
    old=out/"universal-norms"
    cmd=[sys.executable,"-I","-B","-S",str(PACKAGE/"universal-norms/verify.py"),
         "--output",str(old),"--gp",args.gp,"--cc",args.cc,
         "--flint-flags="+args.flint_flags,"--mpfr-lib="+args.mpfr_lib]
    for directory in args.mpfr_include:
        cmd.extend(("--mpfr-include",directory))
    with (out/"upstream.stdout").open("xb") as raw,(out/"upstream.stderr").open("xb") as err:
        subprocess.run(cmd,cwd=out,stdout=raw,stderr=err,check=True,timeout=1500)
    arithmetic(out,old,args.gp)


if __name__=="__main__":
    main()
