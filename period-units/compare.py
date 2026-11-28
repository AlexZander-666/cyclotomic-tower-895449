#!/usr/bin/env python3
"""Check the Gauss pair on all three original directed cyclotomic orbits."""
import argparse
from hashlib import sha256
import json
from math import isqrt
from pathlib import Path
import struct

MAGIC=b"GPABv1\x00\x00"
Q=298483
F=895449
ORDER=2187
LOWER=Path(__file__).resolve().parent/"data"
FROZEN_ORIGINAL_SHA="475c7ae02c651dd4d6478d3dbe6bbf0aeea695bfec697fd10200fa0bdd5134df"


def digest(path):
    with path.open("rb") as file:
        data=sha256()
        while block:=file.read(1<<20):
            data.update(block)
    return data.hexdigest()


def fields(stream):
    assert stream.read(8)==MAGIC
    q,m,n=struct.unpack("<QQQ",stream.read(24))
    assert q>3 and q%4==3 and m==(q-1)//2 and n==m//2+1
    return q,m,n


def read_coeff(stream):
    cell=struct.unpack("<I",stream.read(4))[0]
    sign, size=cell>>31,cell&0x7fffffff
    data=stream.read(size)
    assert len(data)==size and (not size and sign==0 or size and data[-1]!=0)
    value=int.from_bytes(data,"little")
    return -value if sign else value


def folded_poly(path,moduli,root_order):
    folds=[[ [0]*root_order,[0]*root_order ] for _ in moduli]
    with path.open("rb") as stream:
        q,m,n=fields(stream)
        for i in range(n):
            a,b=read_coeff(stream),read_coeff(stream)
            k,r=i%root_order,(m-i)%root_order
            for p,(a_row,b_row) in zip(moduli,folds,strict=True):
                v,w=a%p,b%p
                a_row[k]+=v
                a_row[r]-=v
                b_row[k]+=w
                b_row[r]+=w
        assert stream.read(1)==b""
    return q, [([v%p for v in a],[v%p for v in b]) for p,(a,b) in zip(moduli,folds,strict=True)]


def pair_value(a,b,y,s,p):
    x,t=0,0
    for c,d in zip(reversed(a),reversed(b),strict=True):
        x=(x*y+c)%p
        t=(t*y+d)%p
    inv2=(p+1)//2
    return (x+s*t)*inv2%p,(x-s*t)*inv2%p


def gauss(q,z,p,squares):
    G,val=0,1
    for a in range(1,q):
        val=val*z%p
        G=G+val if squares[a] else G-val
    assert val*z%p==1
    return G%p


def orbit(a,b,p,x,root_order,gauss_value,raw):
    n=root_order//3
    assert len(raw)==n and pow(x,root_order,p)==1!=pow(x,n,p)
    v=x
    values=[]
    swapped_failures=0
    for j,(raw_j,y,r,s) in enumerate(raw):
        assert (raw_j,y)==(j,v)
        plus,minus=pair_value(a,b,v,gauss_value,p)
        assert (plus,minus)==(r,s) and plus and minus
        swapped_failures+=int((minus,plus)!=(r,s))
        values.append([plus,minus,plus*pow(minus,-1,p)%p])
        v=pow(v,4,p)
    assert v==x
    return values,swapped_failures


def compare(pair_path,original_path):
    assert digest(original_path)==FROZEN_ORIGINAL_SHA
    original=json.loads(original_path.read_text())
    assert original["q"]==Q and original["f"]==F and original["root_order"]==ORDER and original["exit_code"]==0
    ps=[r["p"] for r in original["rows"]]
    assert len(set(ps))==3
    q,parts=folded_poly(pair_path,ps,ORDER)
    assert q==Q
    squares=bytearray(Q)
    for i in range(1,(Q+1)//2):
        squares[i*i%Q]=1
    assert not squares[3]
    ans=[]
    for record,(a,b) in zip(original["rows"],parts,strict=True):
        p,z,x5,x6,mu=(record[k] for k in ("p","z","x5","x6","mu2187"))
        assert p>q and p%2 and all(p%d for d in range(3,isqrt(p)+1,2))
        assert (p-1)%(q*ORDER)==0 and pow(z,q,p)==1!=z
        assert pow(x6,3,p)==x5 and pow(mu,ORDER,p)==1!=pow(mu,ORDER//3,p)
        G=gauss(q,z,p,squares)
        assert G==record["gauss"] and G*G%p==(-q)%p
        assert -G*(pow(x6,ORDER//3,p)-pow(x6,-ORDER//3,p))%p==record["sqrt_f"]
        assert record["sqrt_f"]**2%p==F
        U,wrong=orbit(a,b,p,x6,ORDER,G,record["products"])
        lower_path=LOWER/f"p{p}.raw.txt"
        assert digest(lower_path)==record["fifth_original_products"]["sha256"]
        original_lower=[list(map(int,line.split())) for line in lower_path.read_text().splitlines()]
        assert len(original_lower)==record["fifth_original_products"]["rows"]
        V,wrong_lower=orbit(a,b,p,x5,ORDER//3,G,original_lower)
        assert len(U)==729 and len(V)==243 and U
        assert [v[2] for v in U]==record["oriented_units"]
        assert all(pow(v[2],(p-1)//ORDER,p)==pow(mu,r,p)
                   for v,r in zip(U,record["unit_logs"],strict=True))
        for j,(plus,minus,value) in enumerate(V):
            x,y=1,1
            for i in range(3):
                xx,yy,_=U[j+i*243]
                x,y=x*xx%p,y*yy%p
            assert (x,y)==(minus,plus) and x*pow(y,-1,p)%p==pow(value,-1,p)
        assert wrong>0 and wrong_lower>0
        ans.append({"p":p,"z":z,"x6":x6,"x5":x5,"gauss":G,"sqrt_f":record["sqrt_f"],
             "level6_pairs_compared":len(U),"level5_pairs_compared":len(V),
             "B_sign_flip_detected_at_level6":wrong,"B_sign_flip_detected_at_level5":wrong_lower,
             "crossed_unit_product_norm_rows":243,"modular_log_rows_checked":729,
             "folded_pair_sha256":sha256(json.dumps([a,b],separators=(",",":")).encode()).hexdigest()})
        print(f"p={p} matched 729+243 factor pairs and all 729 logs; flipped B fails at {wrong}+{wrong_lower} rows.",flush=True)
    return {"schema":1,"status":"EXACT_GAUSS_PERIOD_EVALUATIONS_MATCH_ORIGINAL","exit_code":0,
         "q":Q,"f":F,"root_order":ORDER,"pair_sha256":digest(pair_path),"original_sha256":digest(original_path),
         "level6_pairs_compared":sum(v["level6_pairs_compared"] for v in ans),
         "level5_pairs_compared":sum(v["level5_pairs_compared"] for v in ans),"rows":ans}


def small(path):
    p,z,q=29,16,7
    assert pow(z,q,p)==1!=z
    with path.open("rb") as stream:
        q0,m,n=fields(stream)
        assert (q0,m,n)==(7,3,2)
        coefficients=[(read_coeff(stream),read_coeff(stream)) for _ in range(n)]
        assert stream.read(1)==b""
    assert coefficients==[(2,0),(1,-1)]
    q1,fold=folded_poly(path,[p],7)
    a,b=fold[0]
    square={i*i%q for i in range(1,q)}
    G=(sum(pow(z,k,p) if k in square else -pow(z,k,p) for k in range(1,q)))%p
    assert G*G%p==-q%p
    for y in range(p):
        wanted=[1,1]
        for k in range(1,q):
            i=int(k not in square)
            wanted[i]=wanted[i]*(1-y*pow(z,k,p))%p
        assert pair_value(a,b,y,G,p)==tuple(wanted)
    print("q=7 compared both original factors at all 29 field points.",flush=True)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("pair",type=Path)
    p.add_argument("original",type=Path)
    p.add_argument("output",type=Path)
    p.add_argument("--small",type=Path)
    a=p.parse_args()
    if a.small:
        small(a.small)
    data=compare(a.pair,a.original)
    tmp=a.output.with_suffix(".tmp")
    tmp.write_text(json.dumps(data,indent=2)+"\n")
    tmp.replace(a.output)


if __name__=="__main__":
    main()
