"""Recompute fixed subgroups and norm images of the certified finite tower model."""

from collections import Counter
from itertools import permutations, product
from math import prod

MODULI = (9, 27, 243)
ZERO = (0, 0, 0)
ID = ((1, 0, 0), (0, 1, 0), (0, 0, 1))


def apply(columns, v):
    return tuple(sum(c * a for c, a in zip(row, v, strict=True)) % m
                 for row, m in zip(zip(*columns, strict=True), MODULI, strict=True))


def reduced_add(x, y):
    return tuple((a + b) % m for a, b, m in zip(x, y, MODULI, strict=True))


def compose(left, right):
    return tuple(apply(left, col) for col in right)


def expt(columns, e):
    current = ID
    for _ in range(e):
        current = compose(columns, current)
    return current


def geometric(columns, count):
    current, total = ID, (ZERO,) * 3
    for _ in range(count):
        total = tuple(reduced_add(a, b) for a, b in zip(total, current, strict=True))
        current = compose(columns, current)
    return total


def order(v):
    e = 1
    while any((e * a) % m for a, m in zip(v, MODULI, strict=True)):
        e *= 3
    return e


def log3(value):
    count = 0
    while value > 1 and value % 3 == 0:
        value //= 3
        count += 1
    assert value == 1
    return count


def group_info(elements):
    histogram = Counter(map(order, elements))
    counts = [sum(histogram[3**j] for j in range(i+1)) for i in range(6)]
    ranks = [log3(y)-log3(x) for x, y in zip(counts, counts[1:])] + [0]
    factors = [3**i for i, (a, b) in enumerate(zip(ranks, ranks[1:]), 1) for _ in range(a-b)]
    assert prod(factors) == len(elements) == counts[-1]
    return {'invariant_factors': factors, 'order': len(elements), 'torsion_counts': counts}


def determinant(columns):
    n = len(columns)
    return sum((-1)**sum(a > b for i, a in enumerate(p) for b in p[i+1:])
               * prod(columns[i][p[i]] for i in range(n)) for p in permutations(range(n)))


def check(data):
    assert data['discriminant'] == 895449 and tuple(data['moduli']) == MODULI
    gc = tuple(map(tuple, data['gamma_class_columns']))
    gu = tuple(map(tuple, data['gamma_unit_columns']))
    assert all(expt(g, 27) == ID and expt(g, 9) != ID for g in (gc, gu))
    ci = expt(gc, 26)
    assert all(ci[j][i] * MODULI[j] % MODULI[i] == 0 for i in range(3) for j in range(3))
    assert gu == tuple(tuple(ci[j][i] * MODULI[j] // MODULI[i] % MODULI[j]
                             for j in range(3)) for i in range(3))
    basis_indices = [abs(determinant(cols)) for cols in data['w_free_columns']]
    caps = {(r['layer'], r['gap']): r['kernel_order'] for r in data['extension_rows']}
    elements = list(product(*(range(m) for m in MODULI)))
    result = []
    rows = []
    for k in range(4):
        sigma_a, sigma_u = expt(gc, 3**k), expt(gu, 3**k)
        ordinary = group_info([v for v in elements if apply(sigma_a, v) == v])
        unit = group_info([v for v in elements if apply(sigma_u, v) == v])
        assert ordinary['order'] == unit['order']
        norms = [geometric(sigma_u, 3**gap) for gap in (4, 5)]
        image_sizes = [len({apply(norm, v) for v in elements}) for norm in norms]
        cap = [caps[k,gap] for gap in (4,5)]
        assert cap == [unit['order']//size for size in image_sizes]
        if k < 2:
            assert ordinary['order'] == data['certified_low_ordinary_class_numbers'][k]
            assert unit['order'] == basis_indices[k]
        rows.append({'ordinary':ordinary,'full_unit_quotient':unit,
                     'finite_negative_norm_image_orders_at_gaps_4_5':image_sizes,
                     'class_extension_kernel_orders_at_gaps_4_5':cap})
        result.append([k, ordinary['order'], unit['order']])
    assert rows == data['reference_rows']
    return result
