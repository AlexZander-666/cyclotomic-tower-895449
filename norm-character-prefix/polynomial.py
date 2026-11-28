"""Find the first missing conductor-nine unit-character constituent by exact root enumeration."""

from fractions import Fraction
from itertools import product
from math import isqrt

def is_prime(n):
    return n >= 2 and all(n % d for d in range(2,isqrt(n)+1))


def last_split_layer(s):
    valuation = 0
    power = s*s-1
    while power % 3 == 0:
        power //= 3
        valuation += 1
    a = valuation-1
    assert s % 3**(a+1) in (1,3**(a+1)-1)
    assert s % 3**(a+2) not in (1,3**(a+2)-1)
    return a


def double_step(x):
    return x**4 - 4*x*x + 2


def cubic_step(x):
    return x*x*x - 3*x


def radicand_polynomial_at(x,k,p):
    for _ in range(k):
        x = cubic_step(x) % p
    return (x+1) % p


def nonsquare(a,p):
    b = pow(a % p,(p-1)//2,p)
    assert b in (1,p-1)
    return int(b == p-1)


def rank(columns):
    pivots = {}
    for c in columns:
        packed = sum(value<<j for j,value in enumerate(c))
        while packed:
            j = packed.bit_length()-1
            if j not in pivots:
                pivots[j] = packed
                break
            packed ^= pivots[j]
    return len(pivots)


def cyclic_projection(bits, j):
    """Average to period 3^j in characteristic two, where the averaging index is odd."""
    d, stride = len(bits),3**j
    assert d % stride == 0
    collapsed = [sum(bits[i::stride])%2 for i in range(stride)]
    return collapsed*(d//stride)


def blocks(bits,k):
    d = 3**k
    assert len(bits) == d
    pieces = []
    lower = cyclic_projection(bits,0)
    assert lower == [0]*d
    for j in range(1,k+1):
        upper = cyclic_projection(bits,j)
        component = [u^v for u,v in zip(upper,lower)]
        f = 2*3**(j-1)
        piece_rank = rank(component[i:]+component[:i] for i in range(d))
        assert piece_rank == (f if any(component) else 0)
        pieces.append({"j":j,"conductor":3**j,"dimension":f,"missing":not any(component),
                       "projected_bits":component,"orbit_rank":piece_rank})
        lower = upper
    return pieces


def inspect(s,k,a):
    d = 3**k
    assert is_prime(s) and s != 3 and s%4 == 3 and k <= a
    roots = [r for r in range(s) if radicand_polynomial_at(r,k,s) == 0]
    assert len(roots) == d
    r0 = min(roots)
    directed = [r0]
    for _ in range(d-1):
        directed.append(double_step(directed[-1])%s)
    assert (double_step(directed[-1])%s == r0 and sorted(directed) == roots)
    bits = [nonsquare(-r,s) for r in directed]
    assert sum(bits)%2 == 0
    pieces = blocks(bits,k)
    missing = [piece["j"] for piece in pieces if piece["missing"]]
    missing_rank = sum(piece["dimension"] for piece in pieces if piece["missing"])
    symbols = [bits[i:]+bits[:i] for i in range(d)]
    r = rank(symbols+[[1]*d])
    assert rank(symbols) == r-1
    assert r == 1+sum(piece["orbit_rank"] for piece in pieces) == d-missing_rank
    result={"s":s,"layer":k,"last_split_layer":a,"s_mod9":s%9,"s_mod27":s%27,"s_mod81":s%81,
            "roots":directed,"minus_t_nonsquare_bits":bits,"minus_t_orbit_character_columns":symbols,
            "components":pieces,"missing_constituents":missing,"positive_unit_local_image_rank":r-1,
            "unit_local_image_rank":r}
    if k >= 2:
        result["missing_phi9"] = 2 in missing
    if k == 2:
        assert result["missing_phi9"] == all(bits[i] == bits[(i+3)%d] for i in range(d))
    return result


def norm_restriction(higher,lower):
    s = higher["s"]
    assert s == lower["s"] and higher["layer"] == lower["layer"]+1
    aggregate = {r:[] for r in lower["roots"]}
    for r,b in zip(higher["roots"],higher["minus_t_nonsquare_bits"],strict=True):
        aggregate[cubic_step(r)%s].append(b)
    assert all(len(a)==3 for a in aggregate.values())
    projected = [sum(aggregate[r])%2 for r in lower["roots"]]
    assert projected == lower["minus_t_nonsquare_bits"]
    return {"from":higher["layer"],"to":lower["layer"],"bits_in_lower_orientation":projected}


def probability_models():
    result = []
    for k in (1,2):
        d = 3**k
        counts = {}
        for initial in product(range(2),repeat=d-1):
            bits = list(initial)+[sum(initial)%2]
            pieces = blocks(bits,k)
            mask = "".join("0" if b["missing"] else "1" for b in pieces)
            counts[mask] = counts.get(mask,0)+1
        model_size=2**(d-1)
        table={}
        for mask,n in sorted(counts.items()):
            expected=1
            for j,bit in enumerate(mask,1):
                if bit == "1":
                    expected *= 2**(2*3**(j-1))-1
            assert n == expected
            prob=Fraction(n,model_size)
            table[mask]={"count":n,"fraction":[prob.numerator,prob.denominator]}
        result.append({"depth":k,"finite_hyperplane_size":model_size,"presence_masks_order_j_ascending":table})
    return result
