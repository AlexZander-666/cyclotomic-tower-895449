#!/usr/bin/env python3
"""Certify integral universal norms and the exact five-step threshold."""

import argparse
import gzip
from hashlib import sha256
import json
from pathlib import Path
import re
import runpy
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor

HERE=Path(__file__).resolve().parent
PACKAGE=HERE.parent
PERIOD=PACKAGE/"period-units/data"
F=895449


def require(ok,message):
    if not ok:
        raise ValueError(message)


def sha(path):
    return sha256(path.read_bytes()).hexdigest()


def read(path):
    return json.loads(path.read_bytes())


def write(path,data):
    with path.open("x") as handle:
        json.dump(data,handle,sort_keys=True,indent=2)
        handle.write("\n")


def run(cmd,out,name,timeout=1200):
    stdout,stderr=(out/f"{name}.{suffix}" for suffix in ("stdout","stderr"))
    with stdout.open("xb") as a,stderr.open("xb") as b:
        result=subprocess.run(list(map(str,cmd)),cwd=out,stdout=a,stderr=b,check=False,timeout=timeout)
    require(result.returncode==0,f"{name} exit {result.returncode}: inspect {stderr}")
    return {"exit_code":0,"stdout_sha256":sha(stdout),"stderr_sha256":sha(stderr)}


def gp_record(path,marker):
    rows=path.read_text().splitlines()
    require(rows and rows[-1]==marker,f"missing {marker}: {path}")
    values={}
    for line in rows[:-1]:
        label,payload=line.split("|",1)
        label=label.lower()
        require(label not in values,"duplicate GP label")
        values[label]=json.loads(payload)
    return values


def gp_warnings_only(path):
    pattern=r"  \*\*\*   Warning: new maximum stack size = [0-9]+ \([0-9.]+ Mbytes\)\."
    require(all(re.fullmatch(pattern,line) for line in path.read_text().splitlines()),
            f"unexpected GP diagnostics in {path}")


def gauss_weights(layer):
    path=PERIOD/f"n{layer}.json.gz"
    clear=gzip.decompress(path.read_bytes())
    record=read(PERIOD/"manifest.json")["coordinates"][f"n{layer}"]
    require(sha256(clear).hexdigest()==record["uncompressed_sha256"],"Gauss source changed")
    source=json.loads(clear)
    d=3**layer
    m=3*d
    require((source["q"],source["n"],source["root_order"],source["gamma"])
            == (298483,layer,m,"X -> X^4, w fixed"),"wrong Gauss unit orientation")
    a,b=[source["U"][k]+[0]*d for k in ("a","b")]
    c=[6*x+3*y for x,y in zip(a,b,strict=True)]
    e=[b[(j-d)%m]-b[(j+d)%m] for j in range(m)]
    def reciprocal_pairs(v):
        return [2*v[0]]+[v[j]+v[-j] for j in range(1,(m+1)//2)]
    return reciprocal_pairs(c),reciprocal_pairs(e)


def field_certification(gp,out):
    phase={}
    for k in (0,1):
        name=f"layer{k}"
        source=HERE/"fields"/f"{name}.gp"
        local=out/f"{name}.gp"
        local.write_bytes(source.read_bytes())
        phase[name]=run([gp,"-q","-f","-s","128M",local.name],out,name)
        gp_warnings_only(out/f"{name}.stderr")
        require(gp_record(out/f"{name}.stdout","CERTIFIED_BNF_AND_UNITS")["pari_version"]==[2,15,4],
                "these ordered fundamental bases use PARI/GP 2.15.4")
        (out/f"{name}.exit").write_text("0\n")
    return phase


def direct(gp,out):
    rows=[]
    logs={}
    for k in (0,1):
        label=f"lattice{k}"
        src=out/f"{label}.gp"
        names=("AT","BT","A0","B0")
        values=gauss_weights(k)+gauss_weights(0)
        argv_gp="".join(name+"=["+",".join(map(str,v))+"];\n" for name,v in zip(names,values,strict=True))
        src.write_text(f'k={k}; binfile="layer{k}.bnf";\n'+argv_gp+(HERE/"unit_lattice.gp").read_text())
        logs[label]=run([gp,"-q","-f","-s","128M",src.name],out,label)
        gp_warnings_only(out/f"{label}.stderr")
        x=gp_record(out/f"{label}.stdout","SIGNED_NORM_UNIT_LATTICES_EXACT")
        field=gp_record(out/f"layer{k}.stdout","CERTIFIED_BNF_AND_UNITS")
        require(all(field[a]==x[b] for a,b in (("field_poly","field_polynomial"),("sqrt","sqrt_coordinates"),
                                               ("t","t_coordinates"),("unit_basis","fundamental_units"))),
                "certified field and oriented unit lattice use different bases")
        rhs=27 if k==0 else 729
        smith=[27] if k==0 else [3,3,81]
        require((x["indices"],x["l_mod_d_smith"],x["l_mod_v_smith"],x["v_mod_d_smith"])==([rhs,rhs,1],smith,smith,[])
                and x["torsion"]==[-1,2,1,1] and x["omit_minus_one_negative_control_index"]==2*rhs,
                "wrong integral quotient or torsion control")
        require(x["gamma_direction_control"]==([1,0,0] if k==0 else [1,1,1]),
                "wrong Gauss orbit")
        if k==0:
            require(x["u_orbit_fundamental_exponent_columns_with_sign"]==[[27,1]],"quadratic orientation")
        require(field["discriminant"]==(F if k==0 else F**3*729) and field["class_number"]==rhs,
                "unexpected ordinary field arithmetic")
        x.update(k=k,field_degree=2*3**k,pari_version=field["pari_version"],bnfcertify=1,
                 field_discriminant=field["discriminant"],class_number=field["class_number"],
                 integral_basis=field["integral_basis"])
        rows.append(x)
    return {"status":"EXACT_INTEGRAL_UNIVERSAL_NORMS_VERIFIED","exit_code":0,"f":F,"layers":rows,"logs":logs}


def bound(tate_path,tables_path):
    tate=read(tate_path)
    require(tate["status"]=="PORTABLE_TATE_DESCENT_CHECKED" and tate["exit_code"]==0,
            "Tate certification failed")
    require(tate["checked"]["first_zero_norm"]=={"0":5,"1":6,"2":7,"3":8},
            "wrong first stabilization layer")
    require(tate["checked"]["tails"]["stable_sources"]==
            "for 3<=k<n, H0 and H1 have factors 3^min(n-k,e), e=2,3,5","wrong stable-tail formula")
    cases={(row["k"],row["d"]):row for row in read(tables_path)["pairs"]}
    early={}
    for k in range(4):
        before,at=[cases[k,d]["H0"]["order"] for d in (4,5)]
        require((before,at)==[(9,27),(243,729),(6561,19683),(19683,59049)][k] and at==3*before,
                "fails exact threshold at a representative base")
        early[str(k)]={"gap4":before,"gap5":at,"last_norm_image_index":at//before}
    require(early["3"]["gap4"]==3**2*3**3*3**4 and early["3"]["gap5"]==3**2*3**3*3**5,
            "stable analytic cutoff failed")
    return {"least_gap_at_every_base":5,"all_bases_last_index":3,"representatives":early,
            "stable_orbits_supply_prime_to_3_saturation":True}


def main():
    require(__debug__,"use Python assertions for the upstream replay")
    if hasattr(sys,"set_int_max_str_digits"):
        sys.set_int_max_str_digits(0)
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
    tate=out/"tate"
    cmd=[sys.executable,"-I","-B","-S",str(PACKAGE/"tate-descent/verify.py"),
         "--output",str(tate),"--gp",args.gp,"--cc",args.cc,"--flint-flags="+args.flint_flags,
         "--mpfr-lib="+args.mpfr_lib]
    for include in args.mpfr_include:
        cmd.extend(("--mpfr-include",include))
    with ThreadPoolExecutor(max_workers=2) as pool:
        upstream=pool.submit(run,cmd,out,"tate")
        field_logs=field_certification(args.gp,out)
        tate_log=upstream.result()
    tate_path=tate/"receipt.json"
    threshold=bound(tate_path,tate/"ordinary-class-comparison.json")
    direct_path=out/"lattice-direct.json"
    first=direct(args.gp,out)
    write(direct_path,first)
    peer_path=HERE/"independent/verify.py"
    peer=runpy.run_path(str(peer_path))["verify"](out,direct_path,tate_path)
    require(peer["status"]=="INDEPENDENT_INTEGRAL_UNIVERSAL_NORMS_VERIFIED" and peer["exit_code"]==0,
            "the independent integral basis and parity computation failed")
    peer_report=out/"lattice-independent.json"
    write(peer_report,peer)
    inputs=[Path(__file__),HERE/"unit_lattice.gp",*sorted((HERE/"fields").glob("*.gp")),
            *sorted((HERE/"independent").glob("*.py"))]
    packet={"status":"PORTABLE_INTEGRAL_UNIVERSAL_NORMS_CHECKED","exit_code":0,"field_discriminant":F,
            "PARI_field_logs":field_logs,"Tate_replay":tate_log,"threshold":threshold,
            "indices":[layer["indices"] for layer in first["layers"]],
            "smith":[layer["l_mod_d_smith"] for layer in first["layers"]],
            "independent_comparisons":peer["direct_comparisons"],
            "scripts_sha256":{str(p.relative_to(HERE)):sha(p) for p in inputs},
            "generated_sha256":{str(p.relative_to(out)):sha(p) for p in (direct_path,peer_report,tate_path)}}
    write(out/"receipt.json",packet)
    print(packet["status"],flush=True)


if __name__=="__main__":
    main()
