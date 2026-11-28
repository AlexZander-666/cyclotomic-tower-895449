#!/usr/bin/env python3
"""Verify all 243 named fifth-layer sextic ideals using the existing generators."""

import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import csv
from io import StringIO
from fractions import Fraction as Rat
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
import runpy
import subprocess
import sys

HERE = Path(__file__).resolve().parent
PACKAGE = HERE.parent
ORDERS = (27,9,3)
I,Q,J,P,H3 = (3,1,0),(9,6,0),(18,0,1),(3,6,0),(18,6,0)


def require(ok,msg):
    if not ok:
        raise ValueError(msg)


def sha(path):
    return sha256(path.read_bytes()).hexdigest()


def read(path):
    return json.loads(path.read_bytes())


def run(command,label,out,payload=None,timeout=750):
    p = subprocess.run(list(map(str,command)),input=payload,capture_output=True,timeout=timeout,check=False)
    stdout,stderr = out/f"{label}.stdout",out/f"{label}.stderr"
    stdout.write_bytes(p.stdout); stderr.write_bytes(p.stderr)
    require(p.returncode==0 and not p.stderr,f"{label} failed, see {stderr}")
    return p.stdout.decode().splitlines()


def p_fifth_shortcut(out):
    p5 = PACKAGE/"fifth-generator/candidate.json"
    method = runpy.run_path(str(PACKAGE/"fifth-generator/verify.py"))
    f4,eta,proof = method["preflight"](PACKAGE/"ideal-generator/candidate.json",PACKAGE/"fourth-generator/candidate.json")
    f5 = method["Real"](5)
    v,digest = method["candidate"](p5,5,f5)
    require(f5.norm(*v[:2])==f5.constant(-2*v[2]**2),"P5 relative norm is not -2")
    G3 = f5.cube_using_norm(*v,-2)
    eta5 = f5.lift(f4,eta)
    check = method["trace_limit_from_eta"](f5,G3,eta5)
    result = {"candidate_sha256":digest,"actual_relative_norm":-2,"cube_trace":check,"eta":proof,
              "scope":"Verified P generator by the cubic unit quotient, with original supplied coordinates"}
    (out/"P5-cubic.json").write_text(json.dumps(result,sort_keys=True,indent=2)+"\n")
    return result,method,f5


def previous_and_embed(out,gp):
    source = PACKAGE/"sextic-fourth/verify.py"
    target = out/"sextic-fourth"
    result = run([sys.executable,"-I","-B","-S",source,"--gp",gp,"--output",target],"prior-fourth",out)
    require(result==["PORTABLE_SEXTIC_FOURTH_GENERATOR_CHECKED"],"v1.11 replay status differs")
    p = read(target/"receipt.json")
    k = p["kernel"]
    require(p["exit_code"]==0 and len(k["K4"])==81 and not k["standard_representative_formulas_require_theta_HNF"],
            "no exact low kernel or directed thetaQ proof")
    q3 = read(target/"sextic-third/receipt.json")
    require(q3["exit_code"]==0 and not q3["full_kernel"]["stable_class_group_order_used"],"prior K3 relies on a stable order")
    return p,q3,target


def embed_old(method,f5):
    paths = {"H3":(3,PACKAGE/"ideal-generator/candidate.json"),"J3":(3,PACKAGE/"sextic-generator/candidate.json"),
             "Q4":(4,PACKAGE/"fourth-generator/candidate.json"),"I4":(4,PACKAGE/"sextic-fourth/candidate.json")}
    result = {}
    for kind,(n,path) in paths.items():
        field = method["Real"](n)
        v,digest = method["candidate"](path,n,field)
        for m in range(n+1,6):
            up = f5 if m==5 else method["Real"](m)
            v = up.lift(field,v)
            field = up
        result[kind] = {"coordinate_sha256":digest,"successive_S3_embeddings":5-n,
                        "embedded_degree":[len(z) for z in v[:2]],"denominator":v[2],
                        "embedded_numerator_sha256":[method["vector_digest"](x) for x in v[:2]]}
    return result


def ideal_witness(out,source_witness,gp):
    base = PACKAGE/"data/low-bridge.gp"
    text = base.read_text().removesuffix("quit(0);\n")
    require("quit(0)" not in text,"unexpected source terminator")
    def coords(key):
        return [str(Rat(v)) for v in source_witness[key]["polynomial_coordinates"]]
    thetaP = coords("theta_P")
    thetaQ = [str(Rat(v)) for v in source_witness["theta_Q_low_first"]]
    thetaH = coords("theta_H3")
    def vector(v):
        return "["+",".join(v)+"]"
    trace = (PACKAGE/"data/low-layers.txt").read_text().splitlines()
    principal = [json.loads(line.split("|")[4]) for line in trace if line.startswith("ORDER|sextic|")]
    records = [vector(x) for x in principal]
    extra = f"""
SFH(a)=idealhnf(N1.nf,a);
SFM(a,b)=idealmul(N1.nf,a,b);
SFP(a,b)=idealpow(N1.nf,a,b);
SFInv(a,b)=idealdiv(N1.nf,a,b);
SFElm(v)=v[1]+v[2]*Z+v[3]*Z^2+S*(v[4]+v[5]*Z+v[6]*Z^2);
SFPN=extend(A[1]); SFQN=extend(A[2]);
SFI=SFH(SFM(SFP(B[1],3),B[2])); SFJ=SFH(SFM(SFP(B[1],18),B[3]));
SFRP=SFH(SFM(SFP(B[1],3),SFP(B[2],6))); SFRQ=SFH(SFM(SFP(B[1],9),SFP(B[2],6)));
SFTP=SFElm({vector(thetaP)}); SFTQ=SFElm({vector(thetaQ)}); SFTH=SFElm({vector(thetaH)});
SFB=[nfbasistoalg(N1.nf,{records[0]}~),nfbasistoalg(N1.nf,{records[1]}~),nfbasistoalg(N1.nf,{records[2]}~)];
SFPow=[27,9,3]; for(i=1,3,if(SFH(SFP(B[i],SFPow[i]))!=SFH(SFB[i]),error("old ideal power")));
SFPTarget=SFH(SFInv(SFPN,SFRP)); SFQTarget=SFH(SFInv(SFQN,SFRQ));
if(SFH(SFTP)!=SFPTarget || SFH(SFTQ)!=SFQTarget || SFH(SFM(SFRP,SFH(SFTP)))!=SFPN,error("wrong P or Q extension directions"));
SFAuto=0; for(i=1,6,my(v=Mod(nfgaloisconj(N1.nf)[i],Q));if(subst(lift(S),x,v)==-S && subst(lift(Z),x,v)==Z,SFAuto=lift(v)));
if(SFAuto==0,error("no original quadratic conjugation"));
SFCubic=bnfinit(x^3-3*x+1,1);
if(SFCubic.no!=1 || bnfcertify(SFCubic)!=1,error("real cubic class number"));
if(SFH(SFM(SFPN,nfgaloisapply(N1.nf,SFAuto,SFPN)))!=SFH(2),error("P times tau(P) is not (2)"));
print("CUBIC_CLASS_NUMBER|",SFCubic.no);
SFPTau=SFH(subst(lift(SFTP),x,SFAuto));
if(SFPTau!=SFH(nfgaloisapply(N1.nf,SFAuto,SFPTarget)) || SFPTau==SFPTarget || SFH(1/SFTP)==SFPTarget,error("P conjugation control"));
print("THETA_P_HNF|",SFPTarget);print("TAU_THETA_P_HNF|",SFPTau);print("THETA_Q_HNF|",SFQTarget);
print("P_HNF|",SFPN);print("STANDARD_P_HNF|",SFRP);
SFPOld=SFH(SFM(SFP(SFPN,3),SFQN));
SFX=vector(27,i,SFP(B[1],i-1)); SFY=vector(9,i,SFP(B[2],i-1)); SFZ=vector(3,i,SFP(B[3],i-1));
SFBasis(a,b,c)=SFH(SFM(SFX[a+1],SFM(SFY[b+1],SFZ[c+1])));
if(SFTH!=SFTP^3*SFTQ*SFB[2]^2 || SFH(SFM(SFH(SFTH),SFBasis(18,6,0)))!=SFPOld,error("theta H3 identity"));
print("THETA_H3_HNF|",SFH(SFTH));
SFRow(a,b,c,d)={{
  my(k=3*a+9*b+18*c+3*d,l=a+6*b+6*d,pv,qv,r,s,T);
  pv=k%27; qv=l%9; r=floor(k/27); s=floor(l/9);
  T=SFH(SFM(SFP(SFI,a),SFM(SFP(SFQN,b),SFM(SFP(SFJ,c),SFP(SFPN,d)))));
  if(SFH(SFInv(T,SFH(SFTQ^b*SFTP^d*SFB[1]^r*SFB[2]^s)))!=SFBasis(pv,qv,c),error("243-class standard HNF"));
  if(d && SFH(SFInv(T,SFH(SFTQ^b*SFB[1]^r*SFB[2]^s)))==SFBasis(pv,qv,c),error("omitting theta_P passed"));
  print("FIFTH|",[pv,qv,c,a,b,c,d,b,d,r,s]);
}};
for(a=0,8,for(b=0,2,for(c=0,2,for(d=0,2,SFRow(a,b,c,d)))));
SFMin(a,b)={{
  my(k=18*a+18*b,l=6*a,pv,qv,r,s,T);
  pv=k%27; qv=l%9; r=floor(k/27); s=floor(l/9);
  T=SFH(SFM(SFP(SFPOld,a),SFP(SFJ,b)));
  if(SFH(SFInv(T,SFH(SFTH^a*SFB[1]^r*SFB[2]^s)))!=SFBasis(pv,qv,b),error("third-layer standard HNF"));
  print("THIRD|",[pv,qv,b,a,b,a,r,s]);
}};
for(a=0,2,for(b=0,2,SFMin(a,b)));
print("SEXTIC_FIFTH_ORIENTED_HNFS_CHECKED");
quit(0);
"""
    payload = (text+extra).encode()
    (out/"independent-hnf.gp").write_bytes(payload)
    logs = run([gp,"-q","-f","-s","256M"],"independent-hnf",out,payload)
    require(logs[-1:]==["SEXTIC_FIFTH_ORIENTED_HNFS_CHECKED"] and "EXT|1|[3, 6, 0]" in logs,"actual P extension orientation missing")
    def at(tag):
        return next(row.split("|",1)[1] for row in logs if row.startswith(tag+"|"))
    facts = {"theta_P_hnf":at("THETA_P_HNF"),"tau_theta_P_hnf":at("TAU_THETA_P_HNF"),
             "theta_Q_hnf":at("THETA_Q_HNF"),"P_HNF":at("P_HNF"),"standard_P_HNF":at("STANDARD_P_HNF"),"theta_H3_hnf":at("THETA_H3_HNF"),
             "certified_real_cubic_class_number":int(at("CUBIC_CLASS_NUMBER")),"P_tau_P_is_2":True,
             "fresh_gp_input_sha256":sha(out/"independent-hnf.gp"),"actual_stdout_sha256":sha(out/"independent-hnf.stdout")}
    for sect,field in (("theta_P","theta_P_hnf"),("theta_H3","theta_H3_hnf")):
        require(source_witness[sect]["ideal_hnf"]==facts[field],"HNFs disagree with the other ideal computation")
    require(source_witness["theta_P"]["tau_ideal_hnf"]==facts["tau_theta_P_hnf"],"thetaP conjugate HNF differs")
    fifth,third = ([json.loads(line.split("|",1)[1]) for line in logs if line.startswith(tag+"|")] for tag in ("FIFTH","THIRD"))
    require(len(fifth)==243 and len(third)==9,"exact HNF replay omitted some classes")
    return facts,fifth,third


def point_coefficients(gens,v):
    return [sum(a*b for a,b in zip(v,x,strict=True)) for x in zip(*gens,strict=True)]


def mod_group(v):
    return tuple(a%m for a,m in zip(v,ORDERS,strict=True))


def group_and_formulas(p,q,h5,h3):
    allpoints = set(product(*(range(m) for m in ORDERS)))
    K3 = {tuple(x) for x in q["full_kernel"]["K3"]}
    K4 = {tuple(x) for x in p["kernel"]["K4"]}
    upper = {x for x in allpoints if mod_group([3*a for a in x]) in K4}
    t9 = {x for x in allpoints if mod_group([9*a for a in x])==(0,0,0)}
    require(upper==t9 and len(upper)==243 and {(x,y,z) for x,y,z in t9 if (x-3*y)%9==0}==K4,
            "norm upper bound differs from the nine-torsion group")
    quotient = lambda x:(x[0]//3-x[1])%3
    require(quotient(P)==1 and quotient(mod_group([-a for a in P]))==2
            and mod_group([3*a for a in P]) in K4 and P not in K4,"P direction has the wrong coset")
    require(all(quotient(mod_group([a+b for a,b in zip(x,y)]))==(quotient(x)+quotient(y))%3 for x,y in product(t9,repeat=2)),
            "coset test is not a group homomorphism")
    axial_control = len({mod_group(point_coefficients((I,Q,J,mod_group([3*a for a in P])),d))
                        for d in product(range(9),range(3),range(3),range(3))})
    require(axial_control==81,"the lower-subgroup direction unexpectedly enlarges the kernel")
    previous = {}
    for a,b in product(range(3),repeat=2):
        raw = point_coefficients((H3,J),(a,b))
        k,l,c = raw
        point = mod_group(raw)
        previous[point] = [*point,a,b,a,k//27,l//9]
    require(set(previous)==K3 and sorted(previous.values())==sorted(h3),"third-layer minimal HNF table differs")
    fifth = {}
    smallest = {}
    for v in product(range(9),range(3),range(3),range(3)):
        a,b,c,d = v
        k,l,m = point_coefficients((I,Q,J,P),v)
        x = mod_group((k,l,m))
        require(x not in fifth and quotient(x)==d,"incorrect unique coset decomposition")
        adjustment = [b,d,k//27,l//9]
        value = {"exponents_I_Q_J_P":list(v),"divide_by_theta_Q_theta_P_beta1_beta2":adjustment}
        fifth[x] = {"class_coordinates":list(x),"d":d,"fifth_layer_formula":value}
        if x==(0,0,0):
            smallest[x] = {"layer":1,"degree":1}
        elif x in K3:
            a,b,e,f,g = previous[x][3:]
            smallest[x] = {"layer":3,"degree":54,"exponents_H3_J":[a,b],"divide_by_theta_H3_beta1_beta2":[e,f,g]}
        else:
            n = 4 if x in K4 else 5
            smallest[x] = {"layer":n,"degree":2*3**n,**value}
    require(set(fifth)==upper,"lower and upper bounds do not coincide")
    derived = sorted([*x,*z["fifth_layer_formula"]["exponents_I_Q_J_P"],*z["fifth_layer_formula"]["divide_by_theta_Q_theta_P_beta1_beta2"]]
                     for x,z in fifth.items())
    require(derived==sorted(h5),"independent standard HNF exponents differ")
    rows = [{**fifth[x],"minimal_generator":smallest[x]} for x in sorted(fifth)]
    counts = dict(Counter(v["layer"] for v in smallest.values()))
    b = dict(Counter(v["d"] for v in fifth.values()))
    require(counts=={1:1,3:8,4:72,5:162} and b=={0:81,1:81,2:81},"wrong first-layer or quotient counts")
    excluded = sorted(allpoints-upper)
    require(len(excluded)==486 and all(x[0]%3 for x in excluded),"wrong excluded classes")
    return {"K5_order":243,"K5_type":[9,9,3],"K4_order":81,"coset_counts":b,"first_layer_counts":counts,
            "minimal_degrees_nontrivial":{"3":54,"4":162,"5":486},"norm_preimage_excluded":excluded,
            "P_coset":1,"tau_P_coset":2,"three_P_substitution_control_order":axial_control,
            "inverse_axis_integer_combinations":{"d=1":[1,0],"d=2":[-1,1]},
            "upper_bound":"norm to F4 triples; its inverse kernel image equals the nine-torsion subgroup",
            "rows":rows}


def standardized_table(rows):
    table = StringIO(newline="")
    writer = csv.writer(table,lineterminator="\n")
    writer.writerow(("x","y","z","coset","first_layer","least_degree","pow_I","pow_Q","pow_J","pow_P",
                     "theta_Q","theta_P","carry_beta1","carry_beta2","minimal_pow_H3","minimal_pow_J",
                     "minimal_theta_H3","minimal_carry_beta1","minimal_carry_beta2"))
    for row in rows:
        ideal = row["fifth_layer_formula"]
        least = row["minimal_generator"]
        third = [*least["exponents_H3_J"],*least["divide_by_theta_H3_beta1_beta2"]] if least["layer"]==3 else [""]*5
        writer.writerow([*row["class_coordinates"],row["d"],least["layer"],least["degree"],
                         *ideal["exponents_I_Q_J_P"],*ideal["divide_by_theta_Q_theta_P_beta1_beta2"],*third])
    return table.getvalue().encode()


def main():
    if hasattr(sys,"set_int_max_str_digits"):
        sys.set_int_max_str_digits(0)
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gp",default="gp")
    parser.add_argument("--output",type=Path,required=True)
    args = parser.parse_args()
    out = args.output.resolve()
    out.mkdir(parents=True,exist_ok=True)
    require(not any(out.iterdir()),"choose a fresh output directory")
    witness = read(HERE/"theta.json")
    with ThreadPoolExecutor(max_workers=3) as pool:
        p5 = pool.submit(p_fifth_shortcut,out)
        before = pool.submit(previous_and_embed,out,args.gp)
        hnf = pool.submit(ideal_witness,out,witness,args.gp)
        hp,method,f5 = p5.result()
        p,q,target = before.result()
        facts,h5,h3 = hnf.result()
    embeddings = embed_old(method,f5)
    require(p["kernel"]["theta_and_representatives"]["ideal_hnf"]==facts["theta_Q_hnf"],
            "thetaQ does not have the prior exact HNF")
    classes = group_and_formulas(p,q,h5,h3)
    table = standardized_table(classes["rows"])
    require(table==(HERE/"representatives.csv").read_bytes(),"replayed representatives differ from the published table")
    (out/"representatives.csv").write_bytes(table)
    packet = {"status":"PORTABLE_SEXTIC_FIFTH_GENERATOR_CHECKED","exit_code":0,"f":895449,
              "source_sha256":sha(Path(__file__)),"theta_sha256":sha(HERE/"theta.json"),
              "representative_table_sha256":sha(out/"representatives.csv"),"P5_exact":hp,
              "prior_fourth_receipt_sha256":sha(target/"receipt.json"),"earlier_generators_embedded_in_F5":embeddings,
              "no_fresh_numerical_coordinate_recovery":True,"ideal_HNF":facts,"classification":classes}
    with (out/"receipt.json").open("x") as file:
        json.dump(packet,file,indent=2,sort_keys=True);file.write("\n")
    print(packet["status"],flush=True)


if __name__=="__main__":
    main()
