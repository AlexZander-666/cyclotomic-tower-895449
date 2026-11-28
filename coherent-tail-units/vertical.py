"""Compare integral vertical norms and certify consecutive sign bases in three exact passages."""

from math import gcd

import horizontal as arithmetic

CASES = ((7, 0, 0), (7, 0, 1), (19, 1, 1))


def sparse(p):
    return [[i,c] for i,c in enumerate(p) if c]


def pivots(columns):
    selected={}
    order=[]
    for column in columns:
        v=sum(b<<j for j,b in enumerate(column))
        while v:
            key=v.bit_length()-1
            if key not in selected:
                selected[key]=v
                order.append(key)
                break
            v^=selected[key]
    return order


def embedded_layer(ring,s,n):
    m=n*s
    v=arithmetic.eta(ring,m,2)
    relative=[e for e in range(1,m,n) if e%s]
    assert len(relative)==s-1
    factors={e:ring.powers([(ring.modulus//m*pow(2,-1,m)*e,1),(-ring.modulus//m*pow(2,-1,m)*e,1)])
             for e in relative}
    assert factors[1]==v
    kernel=[e for e in relative if arithmetic.character(e,s)==1]
    X=ring.product(factors[e] for e in kernel)
    Y=ring.product(factors.values())
    nontrivial=next(e for e in relative if e not in kernel)
    other=ring.product(factors[e] for e in relative if e not in kernel)
    assert ring.mul(X,other)==Y and all(gcd(e,m)==1 for e in relative)
    # Fix the signed horizontal direction by the exact inverse-Frobenius identity.
    c=pow(s,-1,n)
    eta_n=arithmetic.eta(ring,n,2)
    scale=ring.modulus//n*pow(2,-1,n)
    eta_conjugate=ring.powers([(scale*c,1),(-scale*c,1)])
    assert ring.mul(Y,eta_conjugate)==eta_n
    return [v,X,Y], {"kernel":kernel,"quadratic_other_representative":nontrivial}, other


def sign_basis(s,a,k):
    n,d,g=3**(k+1),3**k,3**a
    powers=[pow(2,i,n) for i in range(d)]
    assert len({min(t,n-t) for t in powers})==d and pow(2,d,n) in (1,n-1)
    c=pow(s,-1,n)
    values=[arithmetic.eta_negative(n,2,e)^arithmetic.eta_negative(n,2,e*c) for e in powers]
    orbit=[values[i:]+values[:i] for i in range(d)]
    m=d-g
    basis_pivots=pivots(orbit[:m])
    assert len(basis_pivots)==len(pivots(orbit))==m
    relation=list(range(0,d,g))
    assert all(sum(orbit[j][i] for j in relation)%2==0 for i in range(d))
    if m:
        assert len(pivots(orbit[:m+1]))==m
    return {"k":k,"n":n,"d":d,"g":g,"basis_dimension":m,"sigma2_embedding_exponents":powers,
            "Y_sign_bits":values,"consecutive_basis_sign_columns":orbit[:m],"pivot_rows":basis_pivots,
            "first_relation_powers":relation,"first_relation_degree":m}


def compare_prior(ring, prior, s, k, layer):
    matched=[row for row in prior if row["s"]==s and row["k"]==k]
    if not matched:
        return False
    row,=matched
    scaling=ring.modulus//row["m"]
    b2=next(item for item in row["parameters"] if item["b"]==2)
    X=ring.powers((scaling*i,c) for i,c in b2["preimage_over_quadratic_subfield_sparse"])
    Y=ring.powers((scaling*i,c) for i,c in b2["direct_norm_sparse"])
    assert layer[1:]==[X,Y]
    return True


def case(s,a,k,prior):
    n_hi,n_lo=3**(k+2),3**(k+1)
    ring=arithmetic.CyclotomicRing(n_hi,s)
    lower,lower_group,lower_other=embedded_layer(ring,s,n_lo)
    upper,upper_group,upper_other=embedded_layer(ring,s,n_hi)
    vertical=[1+i*n_lo*s for i in range(3)]
    assert len({e%n_hi for e in vertical})==3 and all(e%n_lo==e%s==1 for e in vertical)
    assert {u*v%ring.modulus for u in vertical for v in vertical}==set(vertical)
    images=[ring.product(ring.aut(z,e) for e in vertical) for z in upper]
    assert images==lower
    assert ring.product(ring.aut(upper_other,e) for e in vertical)==lower_other
    lower_sign,upper_sign=sign_basis(s,a,k),sign_basis(s,a,k+1)
    for info,layer in ((lower_sign,lower),(upper_sign,upper)):
        powers=[pow(2,j,ring.modulus) for j in info["first_relation_powers"]]
        assert ring.product(ring.aut(layer[2],u) for u in powers)==ring.one
    old_powers=[pow(2,j,ring.modulus) for j in lower_sign["first_relation_powers"]]
    lost=ring.product(ring.aut(upper[2],u) for u in old_powers)
    assert lost!=ring.one
    assert ring.product(ring.aut(lost,e) for e in vertical)==ring.one
    d=upper_sign["d"]
    lost_sign=[sum(upper_sign["Y_sign_bits"][(i+j)%d] for j in lower_sign["first_relation_powers"])%2 for i in range(d)]
    assert any(lost_sign)
    assert (lower[2]==ring.one)==(k==a)
    return {"s":s,"a":a,"lower_layer":k,"upper_layer":k+1,"ambient_conductor":ring.modulus,
            "upper_ring_polynomial_sparse":sparse(ring.polynomial),"vertical_automorphisms":vertical,
            "lower_relative_group":lower_group,"upper_relative_group":upper_group,
            "source_order":["eta", "X", "Y"],"lower_embedded_sparse":[sparse(z) for z in lower],
            "upper_sparse":[sparse(z) for z in upper],"vertical_images_sparse":[sparse(z) for z in images],
            "lower_sign_basis":lower_sign,"upper_sign_basis":upper_sign,
            "lower_relation_evaluated_at_upper_sparse":sparse(lost),"lost_relation_sign_bits":lost_sign,
            "lost_relation_norm_exactly_one":True,"X_lower_not_one":lower[1]!=ring.one,"Y_lower_exactly_one":lower[2]==ring.one,
            "matches_frozen_prior_lower":compare_prior(ring,prior,s,k,lower),
            "matches_frozen_prior_upper":compare_prior(ring,prior,s,k+1,upper)}
