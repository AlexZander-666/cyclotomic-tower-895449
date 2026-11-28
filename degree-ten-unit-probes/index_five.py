"""Integer cyclotomic and residue certificate for Q(sqrt(5))Q(zeta_11)^+."""

from argparse import ArgumentParser
from hashlib import sha256
from math import gcd, isqrt, prod
import json
from pathlib import Path

CONDUCTOR = 55
PRECISION = 25
SAMPLING_CONDUCTOR = 275
P = 5

def phi55():
    # Phi_5(X^11) = Phi_5(X) Phi_55(X).
    numerator = [int(i % 11 == 0) for i in range(45)]
    quotient = [0]*41
    for i in range(40,-1,-1):
        quotient[i] = numerator[i+4]
        for j in range(5):
            numerator[i+j] -= quotient[i]
    assert not any(numerator)
    return quotient

POLY = phi55()
LOW = [(i,c) for i,c in enumerate(POLY[:-1]) if c]

def sparse(a):
    return [(i,c) for i,c in enumerate(a) if c]

def reduce_poly(a):
    a=list(a)+[0]*max(0,40-len(a))
    for i in range(len(a)-1,39,-1):
        for j,c in LOW:
            a[i-40+j]-=a[i]*c
    return a[:40]

def powers(terms):
    a=[0]*55
    for i,c in terms:
        a[i%55]+=c
    return reduce_poly(a)

def mul(a,b):
    c=[0]*79
    for i,x in sparse(a):
        for j,y in sparse(b):
            c[i+j]+=x*y
    return reduce_poly(c)

ONE=powers([(0,1)])
MINUS_ONE=powers([(0,-1)])

def multiply(items):
    a=ONE
    for b in items:
        a=mul(a,b)
    return a

def action(a,k):
    return powers((i*k,c) for i,c in sparse(a))

def field_units():
    kernel=[j for j in range(55) if j%5 in (1,4) and j%11 in (1,10)]
    gamma=next(j for j in range(55) if j%5==1 and j%11==3)
    tau=next(j for j in range(55) if j%5==2 and j%11==1)
    cyclic=[pow(gamma,i,55) for i in range(5)]
    embeddings=cyclic+[tau*g%55 for g in cyclic]
    assert sorted(e*k%55 for e in embeddings for k in kernel)==[j for j in range(1,55) if gcd(55,j)==1]
    assert pow(gamma,5,55)==1 and gamma!=1 and pow(tau,2,55) in kernel and tau not in kernel
    eta=powers([(5*5,1),(5*6,1)])
    eps=powers([(11*2,-1),(11*3,-1)])
    r=powers([(11*a,1 if a in (1,4) else -1) for a in range(1,5)])
    assert mul(r,r)==powers([(0,5)])
    assert [2*x for x in eps]==[x+y for x,y in zip(ONE,r,strict=True)]
    assert mul(eps,action(eps,tau))==MINUS_ONE and action(eps,gamma)==eps
    beta=multiply(powers([(0,1),(h,-1)]) for h in kernel)
    assert all(action(beta,h)==beta for h in kernel)
    u_orbit=[action(eta,e) for e in cyclic]
    b_orbit=[action(beta,e) for e in cyclic]
    assert multiply(u_orbit) in (ONE,MINUS_ONE) and multiply(b_orbit)==ONE
    assert all(action(u,tau)==u for u in u_orbit)
    return kernel,cyclic,tau,embeddings,u_orbit,b_orbit,eps

def prime(a):
    return a>=2 and all(a%d for d in range(2,isqrt(a)+1))

def residual_eval(a,z,ell):
    return sum(c*pow(z,i,ell) for i,c in sparse(a))%ell

def row_reduce(rows,mod):
    a=[list(row) for row in rows]
    columns=[]
    order=list(range(len(a)))
    n=0
    det=1
    for j in range(len(a[0])):
        pivot=next((i for i in range(n,len(a)) if a[i][j]%P),None)
        if pivot is None:
            continue
        if pivot!=n:
            det=-det
        a[pivot],a[n]=a[n],a[pivot]
        order[pivot],order[n]=order[n],order[pivot]
        v=a[n][j]%mod
        det=det*v%mod
        inverse=pow(v,-1,mod)
        for i in range(n+1,len(a)):
            c=a[i][j]*inverse%mod
            a[i]=[(x-c*y)%mod for x,y in zip(a[i],a[n],strict=True)]
        columns.append(j)
        n+=1
    return {"rows":order[:n],"columns":columns,"rank_mod5":n,
            "det_modulus_when_square_full_rank":det%mod if n==len(rows)==len(a[0]) else None}

def run(target):
    kernel,cyclic,tau,embeddings,eta,beta,eps=field_units()
    unit_basis=eta[:4]+[eps]+beta[:4]
    batches=[]
    all_rows=[]
    for ell,z275 in ((3301,3281),(3851,980)):
        assert prime(ell) and ell%SAMPLING_CONDUCTOR==1
        assert pow(z275,275,ell)==1 and all(pow(z275,275//d,ell)!=1 for d in (5,11))
        z55,mu=pow(z275,5,ell),pow(z275,11,ell)
        logs={pow(mu,i,ell):i for i in range(25)}
        assert len(logs)==25 and residual_eval(POLY,z55,ell)==0
        records=[]
        for exponent in embeddings:
            z=pow(z55,exponent,ell)
            w=pow(z,5,ell)
            u=[(pow(w,5*g,ell)+pow(w,6*g,ell))%ell for g in cyclic]
            e=-(pow(z,22,ell)+pow(z,33,ell))%ell
            b=[prod((1-pow(z,h*g,ell))%ell for h in kernel)%ell for g in cyclic]
            comparisons=u[:4]+[e]+b[:4]
            assert comparisons==[residual_eval(x,z,ell) for x in unit_basis] and all(comparisons)
            assert prod(b)%ell==1 and prod(u)%ell in (1,ell-1)
            powers25=[pow(c,(ell-1)//25,ell) for c in comparisons]
            row=[logs[v] for v in powers25]
            assert [pow(mu,5*(x%5),ell) for x in row]==[pow(c,(ell-1)//5,ell) for c in comparisons]
            records.append({"exponent":exponent,"z55":z,"values":comparisons,
                            "values_to_l_minus_1_over_25":powers25,"logs_mod25":row})
            all_rows.append(row)
        matrix=[x["logs_mod25"] for x in records]
        for offset in (0,5):
            assert all(sum(matrix[i][j] for i in range(offset,offset+5))%5==0 for j in range(9))
        batches.append({"ell":ell,"zeta275":z275,"mu25":mu,"rows":records,
                        "block_rank_mod5":row_reduce(matrix,5)["rank_mod5"]})

    positions=row_reduce(all_rows,5)
    assert positions["rank_mod5"]==9
    minor=[all_rows[i] for i in positions["rows"]]
    det=row_reduce(minor,25)["det_modulus_when_square_full_rank"]
    assert det is not None and det%5
    assert [x["block_rank_mod5"] for x in batches]==[6,8]
    # The two K-primes at 11 have residue sqrt(5)=±4. In the totally
    # ramified degree-five local extensions the norm of a unit is a fifth power.
    e11=[(1+r)*pow(2,-1,11)%11 for r in (4,-4)]
    fifths=sorted({pow(x,5,11) for x in range(1,11)})
    assert e11==[8,4] and fifths==[1,10] and not set(e11)&set(fifths)

    result={"status":"PRECISION_25_TWO_PRIME_RANK_VERIFIED","exit_code":0,
            "field":"Q(sqrt(5))Q(zeta_11)^+","cyclotomic_conductor":55,"sampling_conductor":275,
            "precision":25,"coefficient_basis":"powers of zeta_55, low degree first",
            "unit_order":["eta","gamma_eta","gamma2_eta","gamma3_eta","epsilon","beta","gamma_beta","gamma2_beta","gamma3_beta"],
            "phi55":POLY,"kernel":kernel,"cyclic_exponents":cyclic,"tau":tau,"embedding_exponents":embeddings,
            "unit_sparse_coordinates":[sparse(u) for u in unit_basis],
            "epsilon_mod11":e11,"local_residue_fifth_powers":fifths,"prime_blocks":batches,
            "minor":{"row_positions":positions["rows"],"matrix_mod25":minor,"det_mod25":det,"det_mod5":det%5},
            "source_sha256":sha256(Path(__file__).read_bytes()).hexdigest(),
            "scope":"Exact unit identity and two-prime full rank at precision 25. The local obstruction uses total ramification over K at 11."}
    with target.open("x") as f:
        json.dump(result,f,indent=2,sort_keys=True)
        f.write("\n")
    print("ranks",*[b["block_rank_mod5"] for b in batches],"joint",len(minor),"det mod25",det,flush=True)

if __name__=="__main__":
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("output",type=Path)
    run(parser.parse_args().output)
