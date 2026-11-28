#!/usr/bin/env python3
"""Enumerate directed residual norm characters without a number-field program."""

from argparse import ArgumentParser
import csv
from hashlib import sha256
import json
from math import isqrt
from pathlib import Path

PRIME_LIMIT = 1000


def chebyshev(index, value, modulus):
    previous, current = 2 % modulus, value % modulus
    for _ in range(index):
        previous, current = current, (value * current - previous) % modulus
    return previous


def split_depth(prime):
    # Replacing s by -s when necessary gives its representative in 1 + 3 Z_3.
    signed = prime if prime % 3 == 1 else -prime
    order = signed - 1
    valuation = 0
    while order % 3 == 0:
        order //= 3
        valuation += 1
    return valuation - 1


def primes(limit):
    sieve = bytearray(b"\x01" * (limit + 1))
    sieve[:2] = b"\x00\x00"
    for divisor in range(2, isqrt(limit) + 1):
        if sieve[divisor]:
            for multiple in range(divisor * divisor, limit + 1, divisor):
                sieve[multiple] = 0
    result = [n for n in range(2, limit + 1) if sieve[n]]
    by_trial = [n for n in range(2, limit + 1)
                if all(n % divisor for divisor in range(2, isqrt(n) + 1))]
    assert result == by_trial
    return result


def rank(columns):
    pivots = {}
    for column in columns:
        value = sum(bit << i for i, bit in enumerate(column))
        while value:
            pivot = value.bit_length() - 1
            if pivot not in pivots:
                pivots[pivot] = value
                break
            value ^= pivots[pivot]
    return len(pivots)


def split_layer(prime, layer):
    degree = 3**layer
    squares = {i * i % prime for i in range(1, prime)}
    roots = [i for i in range(prime) if chebyshev(degree, i, prime) == prime - 1]
    assert len(roots) == degree and 0 not in roots
    root = roots[0]
    directed_roots = []
    for j in range(degree):
        directed_roots.append(root)
        exponent = pow(4, j, 3 * degree)
        assert root == chebyshev(exponent, roots[0], prime)
        root = chebyshev(4, root, prime)
    assert root == roots[0] and sorted(directed_roots) == roots

    raw = [int(-root % prime not in squares) for root in directed_roots]
    assert raw == [int(pow(-root % prime, (prime - 1) // 2, prime) == prime - 1)
                   for root in directed_roots]
    columns = [[raw[(i + j) % degree] for i in range(degree)] for j in range(degree)]
    assert all(sum(column) % 2 == 0 for column in columns)
    positive_rank = rank(columns)
    total_rank = rank([*columns, [1] * degree])
    assert total_rank == positive_rank + 1 and positive_rank <= degree - 1
    if degree <= 3:
        span = {tuple(sum(column[i] for j, column in enumerate(columns) if mask >> j & 1) % 2
                      for i in range(degree)) for mask in range(2**degree)}
        assert len(span) == 2**positive_rank

    previous = []
    if layer:
        previous = [chebyshev(3, t, prime) for t in directed_roots]
        fibers = {base: [t for t, child in zip(directed_roots, previous, strict=True)
                         if child == base] for base in set(previous)}
        for lower_root, upper_roots in fibers.items():
            kappa = 1
            for t in upper_roots:
                kappa = kappa * (-t) % prime
            assert len(upper_roots) == 3 and kappa == -lower_root % prime
    return {
        "layer": layer,
        "degree": degree,
        "roots_in_gamma_order": directed_roots,
        "gamma_image_formula": "C_4(t)=t^4-4t^2+2",
        "b_residues_in_gamma_order": [-root % prime for root in directed_roots],
        "b_nonsquare_bits": raw,
        "orbit_nonsquare_columns": columns,
        "positive_orbit_rank": positive_rank,
        "rank_with_minus_one_at_s": total_rank,
        "rank_if_orbit_generates_positive_units_mod_squares": total_rank,
        "log2_local_index_if_orbit_generates": total_rank,
        "max_log2_local_index": degree,
        "root_projection_to_previous_layer": previous,
    }


def first_inert_step(prime, prior):
    """Evaluate H_2/H_1 at each of the three primes of a depth-one split."""
    assert split_depth(prime) == 1

    def extension(base_root):
        # Residue field F_s[X]/(X^3-3X-base_root).
        assert all((x**3 - 3*x - base_root) % prime != 0 for x in range(prime))

        def mul(left, right):
            result = [0] * 5
            for i, a in enumerate(left):
                for j, b in enumerate(right):
                    result[i + j] += a * b
            for exponent in (4, 3):
                result[exponent - 2] += 3 * result[exponent]
                result[exponent - 3] += base_root * result[exponent]
            return tuple(value % prime for value in result[:3])

        def power(value, exponent):
            result = (1, 0, 0)
            while exponent:
                if exponent % 2:
                    result = mul(result, value)
                value = mul(value, value)
                exponent //= 2
            return result

        x = (0, 1, 0)
        top_b = (0, prime - 1, 0)
        bottom_b = (-base_root % prime, 0, 0)
        assert power(x, prime**3) == x and power(x, prime) != x
        assert power(top_b, prime**2 + prime + 1) == bottom_b
        euler_exponent = (prime**3 - 1) // 2
        b_sign, lift_sign = (power(unit, euler_exponent) for unit in (top_b, bottom_b))
        bottom_sign = pow(bottom_b[0], (prime - 1) // 2, prime)
        assert b_sign == lift_sign == (bottom_sign, 0, 0)
        return {
            "base_root": base_root,
            "irreducible_polynomial_low_first": [-base_root % prime, -3 % prime, 0, 1],
            "residue_degree": 3,
            "b2_residue_norm": bottom_b[0],
            "b2_character": 1 if b_sign[0] == 1 else -1,
            "lifted_b1_character": 1 if lift_sign[0] == 1 else -1,
        }

    return [extension(root) for root in prior["roots_in_gamma_order"]]


def table():
    selected = [s for s in primes(PRIME_LIMIT) if s % 4 == 3 and s % 9 in (1, 8)]
    rows = []
    for s in selected:
        depth = split_depth(s)
        layers = [split_layer(s, k) for k in range(depth + 1)]
        row = {"s": s, "v3_of_s_minus_pm_one": depth + 1,
               "last_complete_split_layer": depth, "layers": layers}
        if depth == 1:
            row["first_inert_step"] = first_inert_step(s, layers[-1])
        rows.append(row)
    return rows


def write_outputs(out):
    rows = table()
    assert len(rows) == 29 and rows[0]["s"] == 19
    case = rows[0]
    assert case["layers"][1]["roots_in_gamma_order"] == [3, 9, 7]
    assert case["layers"][1]["b_nonsquare_bits"] == [0, 1, 1]
    assert case["layers"][1]["positive_orbit_rank"] == 2
    assert case["layers"][1]["rank_with_minus_one_at_s"] == 3

    small = [row for row in rows if row["layers"][1]["positive_orbit_rank"] < 2]
    summary = {
        "status": "SPLIT_QUADRATIC_NORM_CHARACTERS_CHECKED",
        "exit_code": 0,
        "source_sha256": sha256(Path(__file__).read_bytes()).hexdigest(),
        "prime_limit_inclusive": PRIME_LIMIT,
        "arithmetic_scope": "Finite residue data at all completely split layers for the 29 selected rational primes and first cubic residue extensions for the depth-one split primes.",
        "direction": "Row i reduces t to C_(4^i)(least root), column j evaluates gamma^j(-t).",
        "tower_scope": "The unchanged rank in the inert tail is a separate deduction from odd residue degrees and the residue norm pullback.",
        "governing_index": "All-local field-element norm index. The actual unit norm index needs an independent argument; for s=19 the strongly ambiguous bound is sharp.",
        "layer_1_rank_zero_primes": [row["s"] for row in small],
        "all_tail_rank_zero_positive_primes_at_depth_one": [
            row["s"] for row in small if row["last_complete_split_layer"] == 1],
        "last_split_rank_deficient_primes": [
            row["s"] for row in rows if row["layers"][-1]["rank_with_minus_one_at_s"]
            < row["layers"][-1]["max_log2_local_index"]],
        "rows": rows,
    }
    out.mkdir(parents=True, exist_ok=False)
    with (out / "finite-signs.json").open("x") as stream:
        json.dump(summary, stream, indent=2, sort_keys=True)
        stream.write("\n")
    with (out / "prime-scan.csv").open("x", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(("s", "last_split_layer", "positive_orbit_ranks_by_layer",
                         "log2_local_indices_by_layer", "max_final_log2_local_index"))
        for row in rows:
            layers = row["layers"]
            writer.writerow((row["s"], row["last_complete_split_layer"],
                             ";".join(str(layer["positive_orbit_rank"]) for layer in layers),
                             ";".join(str(layer["log2_local_index_if_orbit_generates"])
                                      for layer in layers),
                             layers[-1]["max_log2_local_index"]))
    print("checked 29 primes and all their completely split layers")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    write_outputs(parser.parse_args().output)
