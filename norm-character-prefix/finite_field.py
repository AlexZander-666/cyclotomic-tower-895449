#!/usr/bin/env python3
"""Replay Kummer orbit weights and a directed finite-field prefix."""

from collections import Counter
from fractions import Fraction
from itertools import product
from math import isqrt, prod



def fraction(value):
    return [value.numerator, value.denominator]


def components(layer):
    return [2 * 3**i for i in range(layer)]


def remainder(polynomial, divisor):
    while polynomial and polynomial.bit_length() >= divisor.bit_length():
        polynomial ^= divisor << (polynomial.bit_length() - divisor.bit_length())
    return polynomial


def missing_components(bits):
    assert sum(bits) % 2 == 0
    polynomial = sum(bit << i for i, bit in enumerate(bits))
    missing = []
    step = 1
    while step < len(bits):
        folded = [sum(bits[c::3 * step]) % 2 for c in range(3 * step)]
        absent = all(folded[i] == folded[i + step] == folded[i + 2 * step] for i in range(step))
        factor = 1 | (1 << step) | (1 << (2 * step))
        assert absent == (remainder(polynomial, factor) == 0)
        missing.append(absent)
        step *= 3
    assert step == len(bits)
    return tuple(j for j, absent in enumerate(missing, 1) if absent)


def mask_probability(layer, mask):
    degrees = components(layer)
    hits = prod(2**degree - 1 for j, degree in enumerate(degrees, 1) if j not in mask)
    return Fraction(hits, 2**sum(degrees))


def exact_counts():
    counts = []
    for a in range(3):
        degree = 3**a
        seen = set()
        weighted = Counter()
        unweighted = Counter()
        for bits in product((0, 1), repeat=degree):
            if sum(bits) % 2 or bits in seen:
                continue
            orbit = {bits[j:] + bits[:j] for j in range(degree)}
            mask = missing_components(bits)
            assert all(missing_components(image) == mask for image in orbit)
            highest_present = max({0, *set(range(1, a + 1)).difference(mask)})
            assert len(orbit) == 3**highest_present
            seen.update(orbit)
            weighted[mask] += len(orbit)
            unweighted[mask] += 1
        assert len(seen) == 2**(degree - 1)
        counts.append({"depth": a, "degree": degree, "masks": []})
        for mask, weight in sorted(weighted.items()):
            cond = Fraction(weight, len(seen))
            assert cond == mask_probability(a, mask)
            counts[-1]["masks"].append({
                "missing": mask, "orbit_count": unweighted[mask], "weighted_element_count": weight,
                "finite_fraction": fraction(cond),
            })
    zero = next(row for row in counts[1]["masks"] if row["missing"] == (1,))
    assert zero["orbit_count"] == 1 and len(counts[1]["masks"]) == 2
    assert zero["finite_fraction"] == [1, 4]
    return counts


def exact_a(prime):
    remainder = prime * prime - 1
    a = -1
    while remainder % 3 == 0:
        remainder //= 3
        a += 1
    return a


def primes(bound):
    sieve = bytearray(b"\x01" * (bound + 1))
    sieve[:2] = b"\x00\x00"
    for p in range(2, isqrt(bound) + 1):
        if sieve[p]:
            count = (bound - p*p) // p + 1
            sieve[p*p::p] = b"\x00" * count
    return [p for p in range(7, bound + 1, 4) if sieve[p]]


def quadratic_power(value, exponent, prime):
    # (a,b) represents a + b*i in F_p[i], i^2=-1 for primes p=3 mod 4.
    a, b = 1, 0
    c, d = value
    while exponent:
        if exponent & 1:
            a, b = (a*c - b*d) % prime, (a*d + b*c) % prime
        c, d = (c*c - d*d) % prime, 2*c*d % prime
        exponent >>= 1
    return a, b


def trace_roots(prime, layer):
    degree = 3**layer
    order = 3 * degree
    residues = []
    if prime % order == 1:
        for base in range(2, prime):
            zeta = pow(base, (prime - 1) // order, prime)
            if pow(zeta, order // 3, prime) != 1:
                break
        assert pow(zeta, order, prime) == 1
        conjugate = zeta
        for _ in range(degree):
            residues.append((conjugate + pow(conjugate, -1, prime)) % prime)
            conjugate = pow(conjugate, 4, prime)
        seed = {"extension_degree": 1, "root": [zeta]}
    else:
        assert prime % order == order - 1 and prime % 4 == 3
        for a in range(prime):
            zeta = quadratic_power((a, 1), (prime * prime - 1) // order, prime)
            if quadratic_power(zeta, order // 3, prime) != (1, 0):
                break
        assert quadratic_power(zeta, order, prime) == (1, 0)
        assert quadratic_power(zeta, prime, prime) == quadratic_power(zeta, order - 1, prime)
        conjugate = zeta
        for _ in range(degree):
            residues.append(2 * conjugate[0] % prime)
            conjugate = quadratic_power(conjugate, 4, prime)
        seed = {"extension_degree": 2, "root": list(zeta)}
    assert len(set(residues)) == degree
    start = residues.index(min(residues))
    canonical = residues[start:] + residues[:start]
    assert all((u**4 - 4*u*u + 2) % prime == v
               for u, v in zip(canonical, canonical[1:] + canonical[:1], strict=True))
    return canonical, seed, start


def row(prime, layer):
    roots, seed, rotation = trace_roots(prime, layer)
    bits = [int(pow(-r % prime, (prime - 1) // 2, prime) == prime - 1) for r in roots]
    mask = missing_components(bits)
    return {"s": prime, "last_split_layer": exact_a(prime), "evaluated_layer": layer,
            "roots": roots, "seed": seed, "orbit_rotation_to_smallest_root": rotation,
            "minus_t_nonsquare_bits": bits, "missing_components": mask,
            "missing_phi9": 2 in mask}
