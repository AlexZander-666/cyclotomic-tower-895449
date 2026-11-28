"""Finite reciprocity controls independent of the number-field transcripts."""

def remainder(a, b):
    while a and a.bit_length() >= b.bit_length():
        a ^= b << (a.bit_length() - b.bit_length())
    return a


def gcd(a, b):
    while b:
        a, b = b, remainder(a, b)
    return a


def mul(a, b, modulus):
    result = 0
    while b:
        if b & 1:
            result ^= a
        a <<= 1
        b >>= 1
    return remainder(result, modulus)


def reciprocal(poly):
    return int(f"{poly:b}"[::-1], 2)


def phi_controls():
    result = []
    for exponent in range(1, 5):
        stride = 3**(exponent - 1)
        polynomial = (1 << (2 * stride)) | (1 << stride) | 1
        degree = 2 * stride
        frobenius = [2]
        for _ in range(degree):
            frobenius.append(mul(frobenius[-1], frobenius[-1], polynomial))
        assert frobenius[-1] == 2 and polynomial == reciprocal(polynomial)
        assert gcd(frobenius[degree // 2] ^ 2, polynomial) == 1
        if degree % 3 == 0:
            assert gcd(frobenius[degree // 3] ^ 2, polynomial) == 1
        conductor = 3**exponent
        assert pow(2, stride, conductor) == conductor - 1
        result.append({"conductor": conductor, "degree": degree,
                       "polynomial_low_to_high_bits": polynomial,
                       "irreducible": True, "self_dual": True})
    return result


def residue_2_controls():
    field = 0b1011
    split = []
    irreducible = []
    for z in range(8):
        trace = z ^ mul(z, z, field) ^ mul(mul(z, z, field), mul(z, z, field), field)
        assert trace in (0, 1)
        roots = [y for y in range(8) if mul(y, y, field) ^ y ^ z == 0]
        assert len(roots) == 2 * (1 - trace)
        (irreducible if trace else split).append(z)
    assert len(split) == len(irreducible) == 4
    return {"primary_reduction_polynomial": "X^2+X+z",
            "separable_for_all_z": True,
            "split_z": split, "unramified_quadratic_z": irreducible}


def transpose_circulant(poly, order):
    return sum(((poly >> i) & 1) << ((-i) % order) for i in range(order))


def negative_controls():
    # Equal pullback forms and injective combined map can leave both factors with a kernel.
    points = [(a, b) for a in range(2) for b in range(2)]
    sign_map = {(a, b): (a, a) for a, b in points}
    dyadic = {(a, b): (b, b) for a, b in points}

    def dot(u, v):
        return sum(a * b for a, b in zip(u, v, strict=True)) % 2

    assert all(dot(sign_map[u], sign_map[v]) == dot(dyadic[u], dyadic[v])
               for u in points for v in points)
    assert len({(sign_map[u], dyadic[u]) for u in points}) == 4
    assert len(set(sign_map.values())) == len(set(dyadic.values())) == 2

    # Two C7 cubic simple factors are dual to each other, not to themselves.
    p = 0b1011
    q = reciprocal(p)
    assert q != p
    r = next(poly for poly in range(128)
             if not remainder(poly, 0b11)
             and not remainder(poly, p) and remainder(poly, q) == 1)
    transposed = transpose_circulant(r, 7)
    assert all(remainder(r ^ transposed, factor) == 1 for factor in (p, q))
    assert remainder(r, p) == 0 and remainder(transposed, p) == 1

    # A trace-one dyadic c has Tr(c^2)=1, whereas diag(R+R^t)=0.
    augmented_gram_diagonal = 1 ^ 1
    assert augmented_gram_diagonal == 0
    return {
        "equal_pullbacks_alone": {"pair_injective": True, "ranks_of_maps": [1, 1]},
        "non_self_dual_cyclic_order_seven": {"factor_bits": [p, q], "R_bits": r,
              "transpose_bits": transposed, "R_plus_transpose_is_identity_on_both": True,
              "R_zero_on_first_component": True},
        "diagonal": {"gram": 1, "identity_plus_gram": augmented_gram_diagonal, "R_plus_transpose": 0},
    }
