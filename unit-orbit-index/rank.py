"""Certify the rank of actual unit orbits by residual logarithms and replay their norms."""

from math import gcd, isqrt, lcm

import cyclotomic as old

CASES=((7,0),(7,1),(7,2),(19,0),(19,1),(19,2),(71,0),(71,1))
ELL=5


def sparse(poly):
    return [[i,c] for i,c in enumerate(poly) if c]


def prime(n):
    return n>=2 and all(n%i for i in range(2,isqrt(n)+1))


def depth(s):
    tmp=s*s-1
    a=-1
    while tmp%3==0:
        a+=1
        tmp//=3
    return a


def groups(s,n):
    m=n*s
    rel=[e for e in range(1,m,n) if e%s]
    square=[e for e in rel if old.character(e,s)==1]
    negative=next(e for e in rel if old.character(e,s)==-1)
    kernel=sorted({e%m for a in square for e in (a,-a)})
    assert len(kernel)==s-1 and len(rel)==s-1
    base_lifts=[next(r+t*n for t in range(s) if (r+t*n)%s==1) for r in (pow(4,j,n) for j in range(n//3))]
    f_cosets=base_lifts+[r*negative%m for r in base_lifts]
    assert sorted(e*h%m for e in f_cosets for h in kernel)==[e for e in range(1,m) if gcd(e,m)==1]
    return rel,kernel,base_lifts,f_cosets,negative


def beta_unit(ring,s,n,kernel):
    m=n*s
    scale=ring.modulus//m
    return ring.product(ring.powers([(0,1),(scale*e,-1)]) for e in kernel)


def evaluate(coordinates,x,p):
    return sum(c*pow(x,i,p) for i,c in coordinates)%p


def elimination(matrix,mod):
    if not matrix:
        return [],[]
    a=[list(row) for row in matrix]
    perm=list(range(len(a)))
    used=[]
    cols=[]
    i=0
    for j in range(len(a[0])):
        pivot=next((k for k in range(i,len(a)) if a[k][j]%mod),None)
        if pivot is None:
            continue
        a[i],a[pivot]=a[pivot],a[i]
        perm[i],perm[pivot]=perm[pivot],perm[i]
        used.append(perm[i])
        cols.append(j)
        u=pow(a[i][j],-1,mod)
        for k in range(i+1,len(a)):
            b=a[k][j]*u%mod
            a[k]=[(x-b*y)%mod for x,y in zip(a[k],a[i],strict=True)]
        i+=1
        if i==len(a):
            break
    return used,cols


def determinant(matrix,mod):
    rows=[row.copy() for row in matrix]
    det=1
    for j in range(len(rows)):
        i=next(k for k in range(j,len(rows)) if rows[k][j]%mod)
        if i!=j:
            rows[i],rows[j]=rows[j],rows[i]
            det=-det
        pivot=rows[j][j]%mod
        det=det*pivot%mod
        inv=pow(pivot,-1,mod)
        for i in range(j+1,len(rows)):
            scalar=rows[i][j]*inv%mod
            rows[i]=[(x-scalar*y)%mod for x,y in zip(rows[i],rows[j],strict=True)]
    return det%mod


def roots(p,m,s):
    for x in range(2,p):
        z=pow(x,(p-1)//m,p)
        if pow(z,m//3,p)!=1 and pow(z,m//s,p)!=1:
            break
    else:
        raise ValueError("no cyclotomic root")
    for x in range(2,p):
        mu=pow(x,(p-1)//ELL,p)
        if mu!=1:
            break
    else:
        raise ValueError("no logarithm root")
    assert pow(z,m,p)==pow(mu,ELL,p)==1
    return z,mu


def residue_matrix(s,n,kernel,base_lifts,f_cosets,u_columns,b_columns):
    d=n//3
    m=n*s
    rows=[]
    alpha=[]
    modulus=lcm(m,ELL)
    for multiple in range(1,301):
        p=multiple*modulus+1
        if not prime(p):
            continue
        z,mu=roots(p,m,s)
        log_table={pow(mu,i,p):i for i in range(ELL)}
        raw=[]
        for e in f_cosets:
            t=pow(z,e,p)
            h=(n+1)//2
            u_values=[(pow(t,s*h*f,p)+pow(t,-s*h*f,p))%p for f in base_lifts]
            b_values=[]
            for f in f_cosets:
                value=1
                for g in kernel:
                    value=value*(1-pow(t,f*g,p))%p
                b_values.append(value)
            values=u_values+b_values
            assert all(values) and values==[evaluate(c,t,p) for c in u_columns+b_columns]
            logs=[log_table[pow(x,(p-1)//ELL,p)] for x in values]
            rows.append(logs)
            raw.append({"embedding_exponent":e,"residues":values,"logs_mod_ell":logs})
        alpha.append({"p":p,"zeta_exponent_one":z,"mu_ell":mu,"rows":raw})
        chosen_rows,chosen_cols=elimination(rows,ELL)
        if len(chosen_cols)==2*d-1:
            break
    else:
        raise ValueError("rank not certified in auxiliary prime cap")
    u_rows=[row[:d] for row in rows]
    anti_rows=[[(row[d+j]-row[2*d+j])%ELL for j in range(d)] for row in rows]
    plus_rank=len(elimination(u_rows,ELL)[1])
    anti_rank=len(elimination(anti_rows,ELL)[1])
    assert (plus_rank,anti_rank)==(d-1,d)
    minor=[[rows[i][j] for j in chosen_cols] for i in chosen_rows]
    det=determinant(minor,ELL)
    assert det
    return {"ell":ELL,"auxiliary_primes":alpha,"overall_rank":len(chosen_cols),
            "base_u_character_rank":plus_rank,"relative_beta_over_tau_beta_rank":anti_rank,
            "minor_rows":chosen_rows,"minor_columns":chosen_cols,"minor":minor,"minor_determinant_mod_ell":det}


def exact_layer(s,k):
    assert prime(s) and s%4==3 and s!=3
    n=3**(k+1)
    d=n//3
    m=n*s
    ring=old.CyclotomicRing(n,s)
    rel,kernel,base_lifts,f_cosets,negative=groups(s,n)
    S=ring.mul(ring.powers([(m//3,1),(-m//3,-1)]),ring.powers((n*j,old.character(j,s)) for j in range(1,s)))
    assert ring.mul(S,S)==ring.powers([(0,3*s)])
    assert all(ring.aut(S,e)==S for e in kernel)
    assert all(ring.aut(S,e)==[-a for a in S] for e in f_cosets[d:])
    assert all(ring.aut(S,e)==S for e in base_lifts)

    B=beta_unit(ring,s,n,kernel)
    u=old.eta(ring,n,2)
    b=[ring.aut(B,e) for e in f_cosets]
    u_galois=[ring.aut(u,e) for e in base_lifts]
    assert ring.product(b)==ring.one
    assert all(ring.aut(B,e)==B for e in kernel)
    assert all(ring.aut(u,e)==u for e in rel)
    # The complex conjugate factors are paired and have product |1-zeta^e|^2>0.
    pair_reps=[e for e in kernel if e<m-e]
    assert len(pair_reps)==len(kernel)//2 and set(kernel)=={x%m for e in pair_reps for x in (e,-e)}

    c=pow(s,-1,n)
    pi=ring.powers([(0,2),(s,-1),(-s,-1)])
    Euler=ring.mul(B,ring.aut(B,negative))
    assert ring.mul(Euler,ring.aut(pi,c if gcd(c,m)==1 else c+n))==pi
    a=min(k,depth(s))
    kernel_of_lower_H=base_lifts[::3**a]
    Euler_down=ring.product(ring.aut(Euler,e) for e in kernel_of_lower_H)
    bare_down=ring.product(ring.aut(pi,e) for e in kernel_of_lower_H)
    lower_pi=ring.powers([(0,2),(s*3**(k-a),-1),(-s*3**(k-a),-1)])
    assert Euler_down==ring.one and bare_down==lower_pi and bare_down!=ring.one
    if k<=depth(s):
        assert Euler==ring.one

    u_cols=list(map(sparse,u_galois))
    b_cols=list(map(sparse,b))
    field=residue_matrix(s,n,kernel,base_lifts,f_cosets,u_cols,b_cols)
    vertical=None
    if k:
        low_n=n//3
        _,lo_kernel,_,_,_=groups(s,low_n)
        beta_down=beta_unit(ring,s,low_n,lo_kernel)
        u_down=old.eta(ring,low_n,2)
        g=[1+i*low_n*s for i in range(3)]
        assert ring.product(ring.aut(B,e) for e in g)==beta_down
        assert ring.product(ring.aut(u,e) for e in g)==u_down
        vertical={"group":g,"lower_beta_sparse":sparse(beta_down),"lower_u_sparse":sparse(u_down),
                  "each_norm_exact":True}
    return {"s":s,"k":k,"a":depth(s),"d":d,"n":n,"m":m,"beta_kernel":kernel,"complex_conjugate_pair_reps":pair_reps,
            "field_embedding_exponents":f_cosets,"base_embedding_exponents":base_lifts,"gauss_product_sparse":sparse(S),
            "positive_beta_sparse":sparse(B),"u_beta_orbit_columns_sparse":u_cols+b_cols,
            "column_order":"d u conjugates, d beta conjugates with quadratic sign +, then d beta conjugates with sign -",
            "vertical":vertical,"horizontal_euler_norm_sparse":sparse(Euler),
            "imprimitive_euler_control":{"projection_layer":a,"exact_norm_after_projection":sparse(Euler_down),
                                          "omitting_inverse_Frobenius_factor":sparse(bare_down),"false_if_omitted":True},
            "rank_certificate":field}
