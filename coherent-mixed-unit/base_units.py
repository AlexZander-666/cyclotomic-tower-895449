"""Reconstruct the first three certified real cyclotomic unit orbits."""

def columns_rank_mod2(columns):
    pivots = {}
    for column in columns:
        bits = sum((value % 2) << i for i, value in enumerate(column))
        while bits:
            pivot = bits.bit_length() - 1
            if pivot not in pivots:
                pivots[pivot] = bits
                break
            bits ^= pivots[pivot]
    return len(pivots)


def check_layer(data, k):
    d = 3**k
    m = 3*d
    P = data["polynomial"]
    assert data["pari"] == [2, 15, 4] and data["layer"] == k
    assert data["degree"] == d and data["root_order"] == m
    assert data["bnfcertify"] == data["class_number"] == 1
    assert len(P) == d+1 and P[-1] == 1

    def reduce(a):
        a = list(a) + [0] * max(0, d-len(a))
        for i in range(len(a)-1, d-1, -1):
            for j in range(d):
                a[i-d+j] -= a[i]*P[j]
        return a[:d]

    def mul(a, b):
        product = [0] * (2*d-1)
        for i, a_i in enumerate(a):
            for j, b_j in enumerate(b):
                product[i+j] += a_i*b_j
        return reduce(product)

    def evaluate(coefficients, arg):
        result = [0]*d
        for coefficient in reversed(coefficients):
            result = mul(result, arg)
            result[0] += coefficient
        return result

    one = reduce([1])
    minus_one = reduce([-1])
    two = reduce([2])
    t = reduce([0, 1])
    chebs = [two, t]
    for _ in range(2, m):
        chebs.append([a-b for a, b in zip(mul(t, chebs[-1]), chebs[-2])])
    assert chebs[d] == minus_one
    tags = [pow(4, j, m) for j in range(d)]
    roots = [chebs[tag] for tag in tags]
    orbit = [[-v for v in root] for root in roots]
    assert tags == data["orbit_tags"] and orbit == data["b_orbit"]
    assert len({tuple(root) for root in roots}) == d
    assert all(evaluate(P, root) == [0]*d for root in roots)

    def absolute_norm(value):
        result = one
        for root in roots:
            result = mul(result, evaluate(value, root))
        return result

    fundamental = data["fundamental_units"]
    assert len(fundamental) == d-1
    assert [absolute_norm(unit) for unit in fundamental] == [reduce([n]) for n in data["fundamental_absolute_norms"]]
    assert all(absolute_norm(unit) == one for unit in orbit)
    assert all(absolute_norm(unit) == minus_one for unit in roots)

    def verify_signed_coordinates(unit, coordinates):
        assert len(coordinates) == d
        positive = one if coordinates[-1] == 0 else minus_one
        negative = unit
        for exponent, generator in zip(coordinates[:-1], fundamental):
            if exponent >= 0:
                for _ in range(exponent):
                    positive = mul(positive, generator)
            else:
                for _ in range(-exponent):
                    negative = mul(negative, generator)
        assert coordinates[-1] in (0, 1) and positive == negative

    columns = data["b_signed_columns"]
    for unit, wrong, signed, wrong_signed in zip(orbit, roots, columns, data["wrong_sign_signed_columns"], strict=True):
        verify_signed_coordinates(unit, signed)
        verify_signed_coordinates(wrong, wrong_signed)
        assert signed[:-1] == wrong_signed[:-1] and signed[-1] != wrong_signed[-1]
    rank = columns_rank_mod2([column[:-1] for column in columns])
    assert rank == d-1

    ratio, square_root = data["pi_ratio"], data["pi_ratio_sqrt"]
    assert mul(ratio, [a-b for a, b in zip(two, t)]) == [a-b for a, b in zip(two, chebs[4 % m])]
    assert mul(square_root, square_root) == ratio and absolute_norm(ratio) == one
    verify_signed_coordinates(ratio, data["pi_ratio_signed_coordinates"])
    verify_signed_coordinates(square_root, data["pi_ratio_sqrt_signed_coordinates"])
    assert all(c % 2 == 0 for c in data["pi_ratio_signed_coordinates"])

    if k:
        e = d//3
        embedded_t = chebs[3]
        assert embedded_t == data["subfield_generator_image"]
        assert [tags[i*e] for i in range(3)] == data["relative_norm_kernel_tags"]
        actual = [mul(mul(orbit[j], orbit[j+e]), orbit[j+2*e]) for j in range(e)]
        expected = [[-c for c in chebs[(3*tag) % m]] for tag in tags[:e]]
        assert actual == expected == data["relative_norm_orbit"] == data["relative_norm_target_orbit"]
        assert actual[0] != embedded_t == data["mixed_layer_wrong_sign_target"]
    return {**data, "mod2_rank": rank, "unit_quotient_dimension": d-1, "pi_ratio_mod2_rank": 0}
