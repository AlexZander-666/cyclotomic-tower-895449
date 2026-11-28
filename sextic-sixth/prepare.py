#!/usr/bin/env python3
"""Recover the actual degree-one prime direction and cubic norm generator."""

import argparse
from fractions import Fraction as Rat
from hashlib import sha256
import json
from pathlib import Path
import runpy
import subprocess


HERE = Path(__file__).resolve().parent
PACKAGE = HERE.parent
TRACE = PACKAGE/"data/low-layers.txt"
BRIDGE = PACKAGE/"data/low-bridge.gp"
GP = Path("gp")
OLD_PATH = PACKAGE/"sextic-generator/verify.py"
OLD = runpy.run_path(str(OLD_PATH))
require, mul, power, inv = (OLD[k] for k in ("require","multiply","power","inverse_cubic"))
CU = [1,-3,0,1]


def sha(p):
    return sha256(p.read_bytes()).hexdigest()


def rats(a):
    return [str(v) for v in a]


def prepare(out, gp_program):
    pins = {"source_bnf":(TRACE,"96052910d644349435f99df3e01b3a5da63e2603d00257cf44cd093f7046bfe1"),
            "base_bridge":(BRIDGE,"ca4b20c7f1fe69c48fe57ba785d395f4af67e0e5e1d8c6b850fcdc9e8fef8ede"),
            "prior_arithmetic":(OLD_PATH,"55767a79b577ad094b7e0e5c451a67fa33e3ce827f1fd36e4094efdfcc956700"),
            }
    require(all(sha(p)==want for p,want in pins.values()),"frozen sextic input changed")
    basis,s,t,pol,H,_,powers = OLD["sextic_basis"](TRACE)
    power_basis = [[1,0,0,0,0,0],t,mul(t,t,pol)]
    power_basis += [mul(s,v,pol) for v in power_basis]
    convert = [OLD["solve"](power_basis,v) for v in basis]
    beta = [sum(a*v[j] for a,v in zip(powers[0],convert,strict=True)) for j in range(6)]
    bnorm = OLD["signed_norm"](beta[:3],beta[3:],CU)
    row = list(map(int,H[0][1:-1].split(";")[0].split(",")))
    def eval_at(poly,x,p):
        v=0
        for z in reversed(poly):
            z=Rat(z)
            v=(x*v+z.numerator*pow(z.denominator,-1,p))%p
        return v
    p=row[0]
    require(p==269 and all(p%d for d in range(2,17)) and 3*895449%p!=0,"g1 norm is not an unramified prime")
    x = OLD["solve"](basis,[0,1,0,0,0,0])
    require(all(v.denominator==1 for v in x),"primitive generator is not in the integral basis")
    residues=[1]+[-c%p for c in row[1:]]
    x0=sum(v.numerator*a for v,a in zip(x,residues,strict=True))%p
    t0,s0=eval_at(t,x0,p),eval_at(s,x0,p)
    y=(t0+s0)%p
    require((x0,y,t0,s0)==(115,179,147,32) and [eval_at(v,x0,p) for v in basis]==residues
            and eval_at(pol,x0,p)==eval_at(pol,y,p)==0 and eval_at(s,y,p)==-s0%p,
            "wrong frozen norm-prime orientation")
    gp = BRIDGE.read_text().removesuffix("quit(0);\n")+f"""
SXC=x^3-3*x+1; SXE=bnfinit(SXC,1);
if(SXE.no!=1 || bnfcertify(SXE)!=1,error("real cubic certification"));
SXI=idealadd(SXE.nf,269,x-147);
SXK=bnfisprincipal(SXE,SXI,3);
if(#SXK[1] || idealhnf(SXE.nf,SXK[2])!=idealhnf(SXE.nf,SXI) || idealnorm(SXE.nf,SXI)!=269,error("kappa ideal"));
SXKappa=nfbasistoalg(SXE.nf,SXK[2]);
SXKf=subst(lift(SXKappa),x,Z);
SXTau=0; for(i=1,6,my(v=Mod(nfgaloisconj(N1.nf)[i],Q));if(subst(lift(S),x,v)==-S && subst(lift(Z),x,v)==Z,SXTau=lift(v)));
if(SXTau==0,error("tau direction"));
SXg=B[1]; SXgt=idealhnf(N1.nf,nfgaloisapply(N1.nf,SXTau,SXg));
if(SXg==SXgt || idealnorm(N1.nf,SXg)!=269,error("sextic split prime pair"));
if(idealhnf(N1.nf,idealmul(N1.nf,SXg,SXgt))!=idealhnf(N1.nf,SXKf),error("g1 tau(g1) is not kappa"));
SXb=nfbasistoalg(N1.nf,{powers[0]}~);
if(idealhnf(N1.nf,idealpow(N1.nf,SXg,27))!=idealhnf(N1.nf,SXb),error("beta_1 power HNF"));
print("KAPPA|",vector(3,j,Str(polcoef(lift(SXKappa),j-1))));
print("G1_HNF|",SXg); print("TAU_G1_HNF|",SXgt);
print("BETA_HNF|",idealhnf(N1.nf,SXb)); print("G1_TAU_PRODUCT|",idealhnf(N1.nf,SXKf));
print("SEXTIC_G1_BETA_KAPPA_EXACT");
quit(0);
"""
    src=out/"base-ideals.gp"; src.write_text(gp)
    p=subprocess.run([gp_program,"-q","-f","-s","256M"],input=gp.encode(),capture_output=True,check=False,timeout=45)
    stdout,stderr=out/"base-ideals.stdout",out/"base-ideals.stderr"
    stdout.write_bytes(p.stdout); stderr.write_bytes(p.stderr)
    lines=p.stdout.decode().splitlines()
    require(p.returncode==0 and not p.stderr and lines[-1:] == ["SEXTIC_G1_BETA_KAPPA_EXACT"],"exact g1 ideal replay failed")
    def at(label):
        return next(row.split("|",1)[1] for row in lines if row.startswith(label+"|"))
    k=list(map(Rat,json.loads(at("KAPPA"))))
    u=mul(bnorm,inv(power(k,27,CU)),CU)
    ui=inv(u)
    require(all(x.denominator==1 for x in k+u+ui) and mul(u,ui,CU)==[1,0,0],"cubic normalization is not integral-unit based")
    n=mul(k,ui,CU)
    raw=power(ui,28,CU)
    require(power(n,27,CU)==mul(bnorm,raw,CU) and mul(raw,power(u,28,CU),CU)==[1,0,0],"relative unit normalization failed")
    record={"status":"SEXTIC_G1_BETA_KAPPA_EXACT","exit_code":0,"f":895449,"q":298483,"layer":6,"m":27,
            "provenance_sha256":{k:want for k,(_,want) in pins.items()},"source_sha256":sha(Path(__file__)),
            "beta":rats(beta),"beta_integral_basis":powers[0],"beta_norm":rats(bnorm),"kappa":rats(k),
            "unit":rats(u),"unit_inverse":rats(ui),"expected_relative_norm_G":rats(n),
            "raw_quotient_norm":rats(raw),"cubic_polynomial_low_first":CU,
            "prime_roots":{"p":269,"t1":147,"x":115,"tau_x":179,"sqrt_f":32},
            "HNF":{name:at(name) for name in ("G1_HNF","TAU_G1_HNF","BETA_HNF","G1_TAU_PRODUCT")},
            "phase":{"m":27,"a":7,"b":-1,"normalized_beta":"beta/u^14","normalized_relative_norm":1},
            "files":{"gp_input_sha256":sha(src),"gp_stdout_sha256":sha(stdout),"gp_stderr_sha256":sha(stderr)}}
    with (out/"input.json").open("x") as handle:
        json.dump(record,handle,sort_keys=True,indent=2);handle.write("\n")
    print(record["status"],flush=True)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output",type=Path,required=True)
    p.add_argument("--gp",default=str(GP))
    a=p.parse_args()
    a.output.mkdir(parents=True,exist_ok=True)
    require(not (a.output/"input.json").exists(),"use a fresh output path")
    prepare(a.output,a.gp)
