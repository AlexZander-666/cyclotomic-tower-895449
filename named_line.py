"""Identify the quadratic capitulation line in its concrete ideal basis."""

import csv
from hashlib import sha256
from itertools import product
import json
from math import prod
from pathlib import Path
import subprocess


HERE = Path(__file__).resolve().parent
DATA = HERE/"data"
A0,A1 = (9,3),(27,9,3)


def apply(columns,v,orders):
    return tuple(sum(a*b for a,b in zip(row,v,strict=True))%n
                 for row,n in zip(zip(*columns),orders,strict=True))


def points(orders):
    return product(*(range(n) for n in orders))


def hnf(rows):
    return "["+";".join(",".join(map(str,row)) for row in rows)+"]"


def vector(xs):
    return "["+",".join(map(str,xs))+"]"


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def gp_run(gp,program,out,label):
    proc = subprocess.run([gp,"-q","-f","-s","256M"],input=program,capture_output=True,
                          timeout=90,check=False)
    (out/f"{label}.stdout").write_bytes(proc.stdout)
    (out/f"{label}.stderr").write_bytes(proc.stderr)
    if proc.returncode!=0 or proc.stderr:
        raise ValueError(f"PARI failed during {label}")
    return proc.stdout.decode().splitlines()


def fixed_ideals():
    g, k, u, h, a = {},{},{},{},{}
    for line in (DATA/"low-layers.txt").read_text().splitlines():
        tag,*items = line.split("|")
        if tag=="ACTION":
            g[items[0]] = json.loads(items[1])
        if tag=="POLYNOMIAL_COEFFS":
            k[items[0]] = json.loads(items[1])
        if tag in ("EMBEDDING_COEFFS","AUTOMORPHISM_COEFFS"):
            u[items[0]] = json.loads(items[1])
        if tag=="GENERATOR":
            assert int(items[1])==len(h.setdefault(items[0],[]))+1
            h[items[0]].append(items[2].replace(" ",""))
        if tag=="ORDER" and items[0]=="quadratic":
            i,j = map(int,items[1:3])
            assert i==len(a)+1 and j==(9,3)[i-1]
            a[i] = list(map(int,json.loads(items[3])))
    assert h["quadratic"]==["[2,0;0,1]","[5,4;0,1]"]
    assert [abs(x*x-x*y-223862*y*y) for x,y in a.values()]==[512,125]
    prefix = (
        f'P=Polrev({vector(k["quadratic"])});',
        f'Q=Polrev({vector(k["sextic"])});',
        f'S=Mod(Polrev({vector(u["sqrt_f"])}),Q);',
        f'Z=Mod(Polrev({vector(u["t"])}),Q);',
        f'G=Mod(Polrev({vector(u["sigma"])}),Q);',
        'A='+vector(h["quadratic"])+';',
        'B='+vector(h["sextic"])+';',
        'ALPHA='+vector(vector(c) for c in a.values())+';',
    )
    return prefix,g["sextic_sigma"],list(a.values())


def exact_bridge(gp,out):
    fixture,gamma,principal = fixed_ideals()
    path = DATA/"low-bridge.gp"
    raw = path.read_bytes()
    source_lines = raw.decode().splitlines()
    assert [line.replace(" ","") for line in source_lines[1:9]]==list(fixture)
    result = gp_run(gp,raw,out,"low-bridge")
    assert "VERIFIED|EXACT_PRINCIPAL_IDEAL_IDENTITIES" in result
    assert all(result.count(f"PRINCIPAL_CHECKED|{i}")==1 for i in (1,2))
    rec = {"OLD0":[],"OLD1":[],"EXT":[],"CONJUGATES_PRODUCT":[]}
    recovered_orders = {}
    for line in result:
        tag,*cols=line.split("|")
        if tag in ("BASIS0","BASIS1"):
            recovered_orders[tag[-1]]=json.loads(cols[0])
        if tag in rec:
            assert int(cols[0])==len(rec[tag])+1
            rec[tag].append(json.loads(cols[1]))
    old = []
    for i,orders in enumerate((A0,A1)):
        table = {apply(rec[f"OLD{i}"],v,recovered_orders[str(i)]):v for v in points(orders)}
        assert len(table)==prod(orders)
        old.append(table)
    e = [old[1][tuple(x)] for x in rec["EXT"]]
    rev = {apply(e,v,A1):v for v in points(A0)}
    assert len(rev)==27
    n = [rev[old[1][tuple(x)]] for x in rec["CONJUGATES_PRODUCT"]]
    assert [apply(n,x,A0) for x in e]==[(3,0),(0,0)]
    return gamma,e,n,principal,{"low_bridge_source_sha256":digest(path),
        "stdout_sha256":digest(out/"low-bridge.stdout"),"extension_columns":e,"norm_columns":n,
        "principal_generators":principal}


def t_on_torsion(gamma):
    return sorted({tuple((a-b)%n for a,b,n in zip(apply(gamma,x,A1),x,A1,strict=True))
                   for x in points(A1) if all(3*a%n==0 for a,n in zip(x,A1,strict=True))})


def diagram(gamma,e,n,line,ambient_gamma,layer1,rows):
    # The frozen abstract coordinates identify the tower through the norm maps.
    abstract_gamma = layer1.packet(ambient_gamma)["gamma_columns"]
    abstract = next(r for r in rows if (r["i"],r["m"])==(0,1))
    abs_E,abs_N = (abstract[k] for k in ("extension_columns","norm_columns"))
    assert sorted(apply(abs_E,x,A1) for x in line)==t_on_torsion(abstract_gamma)
    F0,F1 = ((4,0),(6,1)),((1,0,0),(6,2,0),(9,0,1))
    assert len({apply(F0,x,A0) for x in points(A0)})==27
    assert len({apply(F1,x,A1) for x in points(A1)})==729
    assert all(apply(F1,x,A1)==apply(abs_E,y,A1) for x,y in zip(e,F0,strict=True))
    assert all(apply(abs_N,x,A0)==apply(F0,y,A0) for x,y in zip(F1,n,strict=True))
    assert all(apply(abstract_gamma,x,A1)==apply(F1,y,A1) for x,y in zip(F1,gamma,strict=True))
    image = t_on_torsion(gamma)
    concrete = sorted(x for x in points(A0) if apply(e,x,A1) in image)
    assert concrete==sorted(x for x in points(A0) if apply(F0,x,A0) in line)
    assert concrete==[(0,0),(3,1),(6,2)]
    return {"A0_concrete_to_abstract_columns":F0,"A1_concrete_to_abstract_columns":F1,
            "T_on_A1_3_torsion_image":image,"abstract_line":line,"concrete_line":concrete}


def split_necessity(gp,out,tower,principal):
    rows = json.loads((tower/"split-rows.json").read_text())
    M,L = 3**9,3**8
    equations,rhs,probes = [],[],[]
    for row in rows:
        p,x,g,mu = (row[k] for k in ("p","x","gauss","mu"))
        # x is primitive of order 243. Taking x^81 fixes the common base orientation.
        c = pow(x,81,p)
        sqrt_f = -g*(c-pow(c,-1,p))%p
        assert sqrt_f*sqrt_f%p==895449
        w = (sqrt_f-1)*pow(2,-1,p)%p
        lifts = []
        for a,b in principal:
            alpha,tau = (a+b*w)%p,(a-b*(w+1))%p
            assert alpha*tau%p==(a*a-a*b-223862*b*b)%p!=0
            cubic = pow(alpha*pow(tau,-1,p)%p,(p-1)//3,p)
            ell = [i for i in range(3) if pow(mu,i*L,p)==cubic]
            assert len(ell)==1
            lifts.append(L*ell[0])
        third = row["discrete_logs"]["3"]
        assert len(third)==27
        equations.extend(third[i:]+third[:i] for i in range(27))
        rhs.extend([lifts]*27)
        probes.append({"p":p,"lifted_cubic_logarithms":lifts})
    a,b = zip(*rhs)
    k = len(equations)
    gp_input = "\n".join((
        "default(nbthreads,1);",
        f"H=mathnf(concat({hnf(equations)},{M}*matid({k})));",
        f"A={vector(a)}~; B={vector(b)}~;",
        'for(i=0,2,for(j=0,2,print(i,"|",j,"|",denominator(H^-1*(i*A+j*B)))))',
        "quit(0);","",
    )).encode()
    (out/"named-residue.gp").write_bytes(gp_input)
    replay = gp_run(gp,gp_input,out,"named-residue")
    eligible = [tuple((a,b)) for a,b,d in (map(int,s.split("|")) for s in replay) if d==1]
    assert len(replay)==9 and k==81 and eligible==[(0,0),(1,1),(2,2)]
    return {"scope":"necessary condition for principalization, combined with the known kernel order",
            "modulus":M,"equation_count":k,"primes":probes,"surviving_pairs":eligible,
            "stdout_sha256":digest(out/"named-residue.stdout")}


def check(gp,out,tower,layers,line,rows,gamma_A):
    gamma,e,n,principal,bridge = exact_bridge(gp,out)
    low = diagram(gamma,e,n,line,gamma_A,layers[1],rows)
    split = split_necessity(gp,out,tower,principal)
    with (out/"first-capitulation.csv").open() as stream:
        cls = {(int(r["coordinate_0"]),int(r["coordinate_1"])):int(r["first_layer"])
               for r in csv.DictReader(stream) if r["i"]=="0"}
    F = low["A0_concrete_to_abstract_columns"]
    named = {"P":(1,0),"P^3":(3,0),"Q":(0,1),"P^3 Q":(3,1)}
    stages = {label:cls[apply(F,x,A0)] for label,x in named.items()}
    assert stages=={"P":5,"P^3":4,"Q":4,"P^3 Q":3}
    return {"w":"(sqrt(895449)-1)/2","P":"(2,w)","Q":"(5,w-1)","kernel_generator":"[P^3 Q]",
            "generator_coordinates":[3,1],"first_layers":stages,"ideal_bridge":bridge,
            "intrinsic_image":"j_0^1(ker j_0^3)=(gamma-1) A_1[3]","low_diagram":low,
            "independent_split_necessity":split,"source_sha256":digest(Path(__file__))}
