"""Finite F2 controls for the canonical invariant/trace splitting."""



def require(test,message):
    if not test:
        raise ValueError(message)


def remainder(value, modulus):
    while value.bit_length()>=modulus.bit_length():
        value ^= modulus << (value.bit_length()-modulus.bit_length())
    return value


def square(value,modulus):
    result=sum(1<<(2*j) for j in range(value.bit_length()) if value>>j&1)
    return remainder(result,modulus)


def gcd(left,right):
    while right:
        left,right=right,remainder(left,right)
    return left


def cyclotomic(j):
    p=3**(j-1)
    return (1<<(2*p))|(1<<p)|1


def irreducibility(j):
    polynomial=cyclotomic(j)
    degree=2*3**(j-1)
    factors=(2,) if j==1 else (2,3)
    powers=[2]
    for _ in range(degree):
        powers.append(square(powers[-1],polynomial))
    require(powers[degree]==2 and all(gcd(powers[degree//r]^2,polynomial)==1 for r in factors),
            f"irreducible factor failed at conductor 3^{j}")
    return {"conductor":3**j,"dimension":degree,
            "checked_proper_frobenius_exponents":[degree//r for r in factors]}


def xor_sum(rows):
    result=[0]*len(rows[0])
    for row in rows:
        result=[a^b for a,b in zip(row,result,strict=True)]
    return result


def twist_trace_controls(top=5):
    factors=[irreducibility(j) for j in range(1,top+1)]
    pairs=[]
    for n in range(1,top+1):
        require(sum(row["dimension"] for row in factors[:n])==3**n-1,
                "augmentation dimension does not telescope")
        for k in range(n):
            lower=3**k
            repeat=3**(n-k)
            size=lower*repeat
            trace_polynomial=sum(1<<(lower*j) for j in range(repeat))
            # Invariant inclusion repeats a block. Norm sums those blocks.
            # Check the two maps on a full augmentation basis e_i+e_0.
            for j in range(1,lower):
                v=[int(x in (0,j)) for x in range(lower)]
                lifted=v*repeat
                require(xor_sum([lifted[i:i+lower] for i in range(0,size,lower)])==v,
                        "N i is not identity")
            for j in range(1,size):
                actual=[int(x in (0,j)) for x in range(size)]
                norm=xor_sum([actual[i:i+lower] for i in range(0,size,lower)])
                trace=xor_sum([actual[i:]+actual[:i] for i in range(0,size,lower)])
                require(norm*repeat==trace,"i N disagrees with the relative trace")
            for j in range(1,n+1):
                residue=remainder(trace_polynomial,cyclotomic(j))
                require(residue==int(j<=k),"conductor factor has wrong trace projection")
            pairs.append({"k":k,"n":n,"invariant_dimension":lower-1,
                          "norm_kernel_dimension":size-lower,"norm_times_inclusion_is_one":True,
                          "inclusion_times_norm_is_trace":True})
    return {"irreducible_factors":factors,"tested_pairs":pairs,
            "proof_scope":"checks in an abstract augmentation model; the actual natural maps are established by norm and extension"}
