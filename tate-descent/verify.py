#!/usr/bin/env python3
"""Replay cyclic Tate descent with unit and ordinary-class calculations."""

import argparse
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
import runpy
import subprocess
import sys

HERE=Path(__file__).resolve().parent
PACKAGE=HERE.parent


def require(condition,message):
    if not condition:
        raise ValueError(message)


def read(path):
    return json.loads(path.read_bytes())


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def write(path,data):
    with path.open("x") as handle:
        json.dump(data,handle,indent=2,sort_keys=True)
        handle.write("\n")


def transfer(tower,out):
    """Replay the existing transfer algorithm on the same certified tower."""
    code=runpy.run_path(str(PACKAGE/"capitulation.py"))
    stable=code["STABLE"]
    ambient=list(product(*(range(order) for order in code["ORDERS"])))
    class_action,_=code["stable_action"](tower)
    powers=code["powers"](class_action)
    layers=[code["Layer"](code["omega"](i,powers),ambient,code["EYE"] if i==stable else None)
            for i in range(stable+1)]
    require([layer.profile["invariant_factors"] for layer in layers]==code["EXPECTED"],
            "independent transfer group types differ")
    layers.extend([layers[-1]]*(code["LAST"]-stable))
    rows,extensions,norms,_,_=code["maps"](layers,powers)
    identities=code["compositions"](layers,powers,extensions,norms)
    data={"status":"TRANSFER_REPLAYED","exit_code":0,"rows":rows,"composition_checks":identities,
          "source_sha256":digest(PACKAGE/"capitulation.py")}
    receipt = out/"ordinary-ideal-extension.json"
    write(receipt,data)
    return read(receipt)


def group(packet):
    return {key:packet[key] for key in ("invariant_factors","order","torsion_counts")}


def compare(direct,companion):
    require(direct["status"]=="EXACT_TATE_DESCENT_COMPUTED"
            and companion["status"]=="INDEPENDENT_TATE_DESCENT_CHECKED"
            and direct["exit_code"]==companion["exit_code"]==0,"one Tate arithmetic route failed")
    p={(r["k"],r["n"]):r for r in direct["pairs"]}
    q={(r["k"],r["n"]):r for r in companion["pairs"]}
    require(set(p)=={(k,k+d) for k in range(4) for d in range(1,6)}
            and set(q)=={(k,n) for k in range(4) for n in range(k+1,9)}
            and len(direct["pairs"])==20 and len(companion["pairs"])==26,"different finite case coverage")
    for k in range(4):
        require(group(direct["B_layers"][k])==companion["layers"]["B"][str(k)],
                f"different layer {k} unit quotient")
    for key,row in p.items():
        checked=q[key]
        require(group(row["H0"])==checked["H0"]==checked["H0_class_extension_cokernel"]
                and group(row["H1"])==checked["H1"]
                and row["norm_image"]["order"]==checked["norm_image_order"],
                f"the exact methods differ for {key}")
    for row in q.values():
        require(row["H0"]==row["H0_class_extension_cokernel"] and row["H0"]["order"]==row["H1"]["order"],
                "class arithmetic or equal-order control failed")
        k,n,d=(row[key] for key in ("k","n","d"))
        require(d==n-k,"incorrect interval index")
        equal=row["H0"]["invariant_factors"]==row["H1"]["invariant_factors"]
        require(equal==(k>=3 or d<4),f"wrong boundary for {k},{n}")
    first=q[0,4]
    require(first["H0"]["invariant_factors"]==[9] and first["H1"]["invariant_factors"]==[3,3]
            and first["H0"]["torsion_counts"][1]==3 and first["H1"]["torsion_counts"][1]==9,
            "first difference lacks the discriminating three-torsion check")
    first_zero=companion["first_norm_zero_target_by_source"]
    require(first_zero=={"0":5,"1":6,"2":7,"3":8}
            and {str(k): n for k,n in direct["tail"]["finite_base_layers_first_zero_norm_top"].items()}
            =={k:first_zero[k] for k in ("0","1","2")},
            "the infinite tail was not reached")
    return {"overlapping_cases":20,"independent_cases":26,"ordinary_extension_cokernels_checked":26,
            "ordinary_extension_kernels_checked":26,"differ_exactly":"k in {0,1,2} and n-k>=4",
            "first_difference":{"k":0,"n":4,"H0":[9],"H1":[3,3],"relative_degree":81,"absolute_top_degree":162},
            "boundary_2_6":{"H0":q[2,6]["H0"],"H1":q[2,6]["H1"]},
            "first_zero_norm":first_zero,"tails":companion["all_pairs_tail"]}


def main():
    require(__debug__,"enable assertions for exact arithmetic")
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
    require(not any(out.iterdir()),"choose a fresh output directory")
    preceding=out/"unit-saturation"
    cmd=[sys.executable,"-I","-B","-S",str(PACKAGE/"unit-saturation/verify.py"),"--output",str(preceding),
         "--gp",args.gp,"--cc",args.cc,"--flint-flags="+args.flint_flags,"--mpfr-lib="+args.mpfr_lib]
    for directory in args.mpfr_include:
        cmd.extend(("--mpfr-include",directory))
    with (out/"upstream.stdout").open("xb") as log,(out/"upstream.stderr").open("xb") as err:
        subprocess.run(cmd,stdout=log,stderr=err,check=True,timeout=900)
    tower_path=preceding/"tower/receipt.json"
    units_path=preceding/"receipt.json"
    split_path=preceding/"recomputed-split-rows.json"
    tower,units,split=map(read,(tower_path,units_path,split_path))
    require(tower["status"]=="PORTABLE_CERTIFICATE_CHECKED"
            and units["status"]=="PORTABLE_UNIT_SATURATION_CHECKED"
            and tower["exit_code"]==units["exit_code"]==0 and len(split)==3,"wrong upstream evidence")
    smith=HERE/"smith-basis.json"
    extensions=transfer(tower,out)
    direct=runpy.run_path(str(HERE/"direct.py"))["calculate"](read(smith),tower,extensions,split)
    independent=runpy.run_path(str(HERE/"independent.py"))["calculate"](tower,extensions,units)
    write(out/"unit-tate.json",direct)
    write(out/"ordinary-class-comparison.json",independent)
    verified=compare(direct,independent)
    inputs=[smith,HERE/"direct.py",HERE/"independent.py",Path(__file__)]
    evidence=[tower_path,units_path,split_path,out/"ordinary-ideal-extension.json",
              out/"unit-tate.json",out/"ordinary-class-comparison.json"]
    packet={"status":"PORTABLE_TATE_DESCENT_CHECKED","exit_code":0,"field_discriminant":895449,
            "checked":verified,"inputs_sha256":{path.name:digest(path) for path in inputs},
            "generated_sha256":{str(path.relative_to(out)):digest(path) for path in evidence}}
    write(out/"receipt.json",packet)
    print(packet["status"],flush=True)


if __name__=="__main__":
    main()
