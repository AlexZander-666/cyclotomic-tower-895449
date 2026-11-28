"""Verify exact cyclotomic norm identities, signs and character dimensions in three samples."""

from math import gcd, isqrt

SAMPLES = ((7, 0, 2), (19, 1, 2), (19, 1, 1))
PARAMETERS = (2, 4, 5)


def nonzero(poly):
    return [(i,c) for i,c in enumerate(poly) if c]


def cyclotomic(n,s):
    a=n//3
    numerator=[0]*(2*a*s+1)
    quotient=[0]*(2*a*(s-1)+1)
    for i in (0,a*s,2*a*s):
        numerator[i]=1
    for i in range(len(quotient)-1,-1,-1):
        c=numerator[i+2*a]
        quotient[i]=c
        for j in (0,a,2*a):
            numerator[i+j]-=c
    assert not any(numerator) and quotient[0]==quotient[-1]==1
    return quotient


class CyclotomicRing:
    def __init__(self,n,s):
        self.modulus=n*s
        self.polynomial=cyclotomic(n,s)
        self.d=len(self.polynomial)-1
        self.lower=nonzero(self.polynomial[:-1])
        self.one=[1]+[0]*(self.d-1)

    def reduce(self,coeff):
        d=self.d
        coeff=list(coeff)+[0]*max(0,d-len(coeff))
        for i in range(len(coeff)-1,d-1,-1):
            if c:=coeff[i]:
                for j,p in self.lower:
                    coeff[i-d+j]-=c*p
        return coeff[:d]

    def powers(self, terms):
        coefficients=[0]*self.modulus
        for e,c in terms:
            coefficients[e%self.modulus]+=c
        return self.reduce(coefficients)

    def mul(self,left,right):
        coefficients=[0]*(2*self.d-1)
        for i,a in nonzero(left):
            for j,b in nonzero(right):
                coefficients[i+j]+=a*b
        return self.reduce(coefficients)

    def product(self,factors):
        value=self.one
        for factor in factors:
            value=self.mul(value,factor)
        return value

    def aut(self, value, exponent):
        assert gcd(exponent,self.modulus)==1
        return self.powers((i*exponent,c) for i,c in nonzero(value))


def character(a,p):
    h=pow(a%p,(p-1)//2,p)
    assert h in (1,p-1)
    return 1 if h==1 else -1


def eta(ring, root_order, b):
    assert 1<=b<root_order and gcd(b,root_order)==1
    half=pow(2,-1,root_order)
    scale=ring.modulus//root_order
    return ring.powers((scale*((1-b)*half+j),1) for j in range(b))


def eta_negative(order,b,exponent):
    # The denominator sin(pi*e/order) is positive for 0<e<order.
    # The half-exponent normalization contributes (-1)^((b-1)*e).
    e=exponent%order
    assert e and gcd(e,order)==1 and (b*e)%order
    return ((b-1)*e+b*e//order)%2


def rank(columns):
    basis={}
    for column in columns:
        v=sum(c<<i for i,c in enumerate(column))
        while v:
            j=v.bit_length()-1
            if j not in basis:
                basis[j]=v
                break
            v^=basis[j]
    return len(basis)


def norm_projection(bits, stride):
    assert len(bits)%stride==0
    return [sum(bits[i::stride])%2 for i in range(stride)]*(len(bits)//stride)


def rotate(bits,j):
    return bits[j:]+bits[:j]


def norm_case(s,a,k):
    assert s>=2 and all(s%p for p in range(2,isqrt(s)+1)) and s%4==3 and s!=3
    v=s*s-1
    for _ in range(a+1):
        assert v%3==0
        v//=3
    assert v%3 and k>=a
    n,d=3**(k+1),3**k
    m=n*s
    ring=CyclotomicRing(n,s)
    assert ring.d==2*d*(s-1)
    assert ring.mul(ring.powers([(m-1,1)]),ring.powers([(1,1)]))==ring.one

    relative=[e for e in range(1,m,n) if e%s]
    excluded,=[e for e in range(1,m,n) if e%s==0]
    assert len(relative)==s-1 and len({e%s for e in relative})==s-1
    c=pow(s,-1,n)
    assert excluded==s*c
    square=[e for e in relative if character(e,s)==1]
    nonsquare=[e for e in relative if character(e,s)==-1]
    assert len(square)==len(nonsquare)==(s-1)//2
    assert {u*v%m for u in square for v in square}==set(square)
    witness=nonsquare[0]
    assert {witness*u%m for u in square}==set(nonsquare)

    # The quadratic Gauss sums give an exact element defining the named F over H.
    s_gauss=ring.powers((n*r,character(r,s)) for r in range(1,s))
    three_gauss=ring.powers([(m//3,1),(-m//3,-1)])
    assert ring.mul(s_gauss,s_gauss)==ring.powers([(0,-s)])
    assert ring.mul(three_gauss,three_gauss)==ring.powers([(0,-3)])
    sqrt_3s=ring.mul(three_gauss,s_gauss)
    assert ring.mul(sqrt_3s,sqrt_3s)==ring.powers([(0,3*s)])
    assert ring.aut(sqrt_3s,-1)==sqrt_3s
    for e in relative:
        assert ring.aut(sqrt_3s,e)==[character(e,s)*c_i for c_i in sqrt_3s]

    # Choose the H-embedding lifts with residue one modulo s and with a fixed sign of the Gauss product.
    g=[pow(4,j,n) for j in range(d)]
    e_lifts=[next(g_j+t*n for t in range(s) if (g_j+t*n)%s==1) for g_j in g]
    for e in e_lifts:
        assert ring.aut(sqrt_3s,e)==sqrt_3s
    scalar_power=next(j for j in range(d) if c%n in (g[j],(-g[j])%n))
    assert d//gcd(d,scalar_power)==3**(k-a)
    residue_action_distinct=(c-s)%n!=0 and (c+s)%n!=0

    rows=[]
    for b in PARAMETERS:
        base=eta(ring,n,b)
        upper=eta(ring,m,b)
        assert ring.aut(base,-1)==base and ring.aut(upper,-1)==upper
        b_inverse=pow(b,-1,m)
        assert ring.mul(upper,ring.aut(eta(ring,m,b_inverse),b))==ring.one
        denom=ring.powers((s*((1-b)*pow(2,-1,n)+j)*c,1) for j in range(b))
        factors={e:ring.aut(upper,e) for e in relative}
        direct=ring.product(factors.values())
        xi=ring.product(factors[e] for e in square)
        xi_other=ring.product(factors[e] for e in nonsquare)
        assert all(ring.aut(xi,e)==xi for e in square)
        assert ring.aut(xi,witness)==xi_other
        assert ring.mul(xi,xi_other)==direct
        assert ring.mul(direct,denom)==base
        assert (direct==ring.one)==(k==a)

        signs_at_H=[eta_negative(n,b,u)^eta_negative(n,b,u*c) for u in g]
        signs_xi=[sum(eta_negative(m,b,u*e) for e in square)%2 for u in e_lifts]
        signs_xi_other=[sum(eta_negative(m,b,u*e) for e in nonsquare)%2 for u in e_lifts]
        assert signs_at_H==[x^y for x,y in zip(signs_xi,signs_xi_other,strict=True)]
        assert norm_projection(signs_at_H,3**a)==[0]*d
        components=[]
        previous=norm_projection(signs_at_H,1)
        assert previous==[0]*d
        for j in range(1,k+1):
            projection=norm_projection(signs_at_H,3**j)
            component=[u^v for u,v in zip(previous,projection,strict=True)]
            component_rank=rank(rotate(component,i) for i in range(d))
            assert component_rank in (0,2*3**(j-1)) and (j>a or component_rank==0)
            components.append({"j":j,"conductor":3**j,"character_sign_bits":component,"rank":component_rank})
            previous=projection
        orbit_rank=rank(rotate(signs_at_H,i) for i in range(d))
        assert orbit_rank==sum(row["rank"] for row in components)

        inverse_orientation={"applicable":residue_action_distinct}
        if residue_action_distinct:
            wrong_denom=ring.powers((s*((1-b)*pow(2,-1,n)+j)*s,1) for j in range(b))
            delta=[x-y for x,y in zip(ring.mul(direct,wrong_denom),base,strict=True)]
            assert any(delta)
            i,c_i=next(iter(nonzero(delta)))
            inverse_orientation.update({"wrong_forward_frobenius_rejected":True,"first_nonzero_coefficient":[i,c_i]})
        else:
            assert s%n==c%n==1 and direct==ring.one

        rows.append({"b":b,"direct_norm_sparse":nonzero(direct),"eta_n_sparse":nonzero(base),
                     "inverse_frobenius_eta_n_sparse":nonzero(denom),"preimage_over_quadratic_subfield_sparse":nonzero(xi),
                     "quadratic_conjugate_preimage_sparse":nonzero(xi_other),"two_horizontal_preimage_sign_rows":[signs_xi,signs_xi_other],
                     "norm_sign_bits":signs_at_H,"character_components":components,"sign_orbit_rank":orbit_rank,
                     "orientation_control":inverse_orientation})
    whole_rank=rank(rotate(row["norm_sign_bits"],i) for row in rows for i in range(d))
    assert whole_rank==rows[0]["sign_orbit_rank"]==d-3**a
    assert rank(rotate([eta_negative(n,2,u) for u in g],i) for i in range(d))==d
    return {"s":s,"a":a,"k":k,"n":n,"m":m,"degree_complex":ring.d,
            "defining_polynomial_sparse":nonzero(ring.polynomial),"sqrt_3s_gauss_product_sparse":nonzero(sqrt_3s),
            "relative_automorphism_exponents":relative,"excluded_exponent":excluded,"L_over_F_kernel_exponents":square,
            "L_over_F_other_coset_exponents":nonsquare,"quadratic_conjugation_exponent":witness,
            "H_embedding_exponents":g,"H_embedding_lifts_to_L":e_lifts,
            "inverse_frobenius_exponent":c,"inverse_frobenius_as_gamma_power":scalar_power,
            "relative_extension_degree":3**(k-a),"expected_new_dimension":d-3**a,"certified_new_sign_span_dimension":whole_rank,
            "parameters":rows,"orientation":"zeta_n=zeta_m^s; gamma is exponent 4; Gauss product labels the quadratic sign"}
