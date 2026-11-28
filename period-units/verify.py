#!/usr/bin/env python3
"""Replay the exact Gauss identity, all seven integral units, and original products."""
import argparse
import gzip
from hashlib import sha256
import json
import lzma
from pathlib import Path
import runpy
import subprocess
import sys

HERE = Path(__file__).resolve().parent
DATA = HERE/"data"
Q = 298483
D = 895449


def require(statement,message):
    if not statement:
        raise ValueError(message)


def digest(data):
    return sha256(data).hexdigest()


def run(argv,out,name,timeout=180):
    proc=subprocess.run(list(map(str,argv)),capture_output=True,check=False,timeout=timeout)
    (out/f"{name}.stdout").write_bytes(proc.stdout)
    (out/f"{name}.stderr").write_bytes(proc.stderr)
    require(proc.returncode==0,f"{name} exited {proc.returncode}; see its logs")
    return proc


def compile_program(cc,source,out,flint_prefix=None,requires_flint=False):
    command=[cc,"-O3","-std=c17","-Wall","-Wextra","-Werror"]
    link=[]
    if requires_flint:
        if flint_prefix:
            triplet=subprocess.check_output([cc,"-dumpmachine"],text=True).strip()
            include=flint_prefix/"include"
            for path in (include,include/triplet):
                command+=["-I",path]
            candidates=(flint_prefix/"lib"/triplet,flint_prefix/"lib",flint_prefix/"lib64")
            path=next((x for x in candidates if (x/"libflint.so").is_file()),None)
            require(path is not None,"could not find libflint.so beneath --flint-prefix")
            link+=["-L",path,f"-Wl,-rpath,{path}"]
        link+=["-lflint","-lgmp"]
    exe=out/source.removesuffix(".c")
    run([*command,HERE/source,*link,"-o",exe],out,"build-"+exe.name)
    return exe


def checked_units(rows,manifest):
    result={}
    require([r["n"] for r in rows]==list(range(7)),"expected all seven layers")
    for n,row in enumerate(rows):
        count=2*(3**n)
        require(row["q"]==Q and row["root_order"]==3**(n+1),"wrong layer, prime or root order")
        require(row["quadratic_constant"]==(Q+1)//4,"wrong quadratic basis")
        require(row["inverse_exponent"]*Q%row["root_order"]==1,"incorrect geometric inverse")
        for v in (row["U"],row["F_plus"]):
            require(len(v["a"])==len(v["b"])==count,"wrong power-basis coordinate count")
        reproduced={"schema":"oriented-cyclotomic-unit/v1",**row,
            "quadratic_relation":"w^2-w+(q+1)/4=0","actual_basis":"a(X)+w*b(X), w=(1+s)/2",
            "tau":"X fixed, w -> 1-w","complex_conjugation":"X -> X^-1, w -> 1-w",
            "gamma":"X -> X^4, w fixed","adjacent_norm":"inverse of previous layer" if n else None}
        filename=f"n{n}"
        expected=gzip.decompress((DATA/(filename+".json.gz")).read_bytes())
        meta=manifest["coordinates"][filename]
        require(len(expected)==meta["uncompressed_bytes"] and digest(expected)==meta["uncompressed_sha256"],
                f"coordinate digest differs at {filename}")
        require(reproduced==json.loads(expected),f"coordinate replay differs at {filename}")
        result[filename]={"exact_match":True,"root_order":row["root_order"],"integers_per_block":count,"sha256":digest(expected)}
    return result


def main():
    sys.set_int_max_str_digits(0)
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path,required=True)
    parser.add_argument("--cc",default="cc")
    parser.add_argument("--flint-prefix",type=Path)
    parser.add_argument("--rebuild-pair",action="store_true")
    args=parser.parse_args()
    out=args.output.resolve()
    out.mkdir(parents=True,exist_ok=True)
    require(not any(out.iterdir()),"select an empty output directory")
    manifest=json.loads((DATA/"manifest.json").read_text())
    require((manifest["release"],manifest["q"],manifest["discriminant"],manifest["highest_layer"],
             manifest["gauss_norm_coefficient_count"])==("v1.13.0",Q,D,6,Q),"unexpected release scope")
    pair_bytes=lzma.decompress((DATA/"pair.low.bin.xz").read_bytes())
    require(digest(pair_bytes)==manifest["uncompressed_pair_sha256"],"Gauss pair digest differs")
    pair_path=out/"pair.low.bin"
    pair_path.write_bytes(pair_bytes)
    original=lzma.decompress((DATA/"original-residue.json.xz").read_bytes())
    require(digest(original)==manifest["uncompressed_public_orbit_sha256"],"original orbit digest differs")
    original_path=out/"original-residue.json"
    original_path.write_bytes(original)
    ring=compile_program(args.cc,"gauss_ring.c",out,args.flint_prefix,True)
    proc=run([ring,pair_path,6],out,"exact-ring")
    require(proc.stderr==b"A^2 + q B^2 verified over the integers, q=298483\n",
            "missing complete integer norm check")
    data=checked_units(list(map(json.loads,proc.stdout.splitlines())),manifest)
    compare=runpy.run_path(str(HERE/"compare.py"))["compare"]
    result=compare(pair_path,original_path)
    split=compile_program(args.cc,"split-original.c",out)
    reproduced=0
    for row in json.loads(original)["rows"]:
        p,z=row["p"],row["z"]
        for layer,size in ((5,243),(6,729)):
            x=row[f"x{layer}"]
            raw=run([split,p,z,x,size],out,f"original-n{layer}-p{p}")
            expected=row["fifth_original_products"] if layer==5 else row["sixth_original_products"]
            require(not raw.stderr and digest(raw.stdout)==expected["sha256"] and
                    len(raw.stdout.splitlines())==size,"direct Euler-product replay differs")
            if layer==6:
                require([list(map(int,v.split())) for v in raw.stdout.splitlines()]==row["products"],
                        "incompatible sixth-layer product table")
            reproduced+=size
    require(reproduced==2916 and result["level6_pairs_compared"]==2187 and result["level5_pairs_compared"]==729,
            "incomplete original comparison")
    if args.rebuild_pair:
        exe=compile_program(args.cc,"gauss_pair.c",out,args.flint_prefix,True)
        generated=out/"pair.reconstructed.bin"
        run([exe,Q,196,4,generated],out,"rebuild-pair")
        require(generated.read_bytes()==pair_bytes,"full CRT reconstruction differs")
    result.update({"status":"PERIOD_UNITS_PUBLIC_REPLAY_VERIFIED","release":"v1.13.0",
         "norm_identity_coefficient_count":Q,"root_order":2187,"highest_layer":6,
         "original_products_reproduced":reproduced,"coordinates":data,"rebuilt_pair":args.rebuild_pair})
    (out/"receipt.json").write_text(json.dumps(result,indent=2)+"\n")
    print(f"Verified {Q} norm coefficients, layers 0–6, and {reproduced} original factor pairs.",flush=True)


if __name__=="__main__":
    main()
