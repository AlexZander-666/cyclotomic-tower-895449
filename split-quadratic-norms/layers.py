#!/usr/bin/env python3
"""Join the frozen sextic unit results to independent local-character lower bounds."""

import json

class UnclosedBounds(ValueError):
    """The two receipts leave a gap between the proven bounds."""


def require(test, failure):
    if not test:
        raise ValueError(failure)


def power_evaluation(coefficients, root, prime):
    value = 0
    for entry in reversed(coefficients):
        value = (value * root + entry) % prime
    return value


def residue_bit(value, prime):
    symbol = pow(value, (prime - 1) // 2, prime)
    require(symbol in (1, prime - 1), "unit residue vanished")
    return int(symbol == prime - 1)


def actual_first_layer(s, local, direct):
    require(direct["s"] == s and direct["status"] == "EXACT" and direct["exit_code"] == 0
            and direct["bnfcertify"] == [1, 1] and direct["base_poly"] == [1, -3, 0, 1],
            f"s={s}: uncertified sextic unit calculation")
    roots = local["roots_in_gamma_order"]
    require(direct["roots_gamma_order"] == roots
            and direct["b_local_nonsquare_bits_at_s"] == local["b_nonsquare_bits"],
            f"s={s}: first-layer orientation mismatch")
    units = [*direct["base_units"], [-1, 0, 0]]
    require(len(units) == 3, f"s={s}: missing base unit coordinates")
    places = [(2, 3), *((root, s) for root in roots)]
    characters = [[residue_bit(power_evaluation(unit, root, prime), prime)
                   for unit in units] for root, prime in places]
    require(characters == direct["local_rows_in_base_signed_basis"],
            f"s={s}: wrong place or sign in the signed-unit basis")
    allowed = [mask for mask in range(8)
               if all(not sum(bit for i, bit in enumerate(char) if mask >> i & 1) % 2
                      for char in characters)]
    norms = direct["quadratic_norms_in_base_signed_unit_basis"]
    require(len(norms) == 6 and all(len(row) == 3 for row in norms),
            f"s={s}: missing actual norms of sextic units")
    image = {0}
    for row in norms:
        value = sum((entry % 2) << i for i, entry in enumerate(row))
        image |= {old ^ value for old in image}
    require(sorted(image) == direct["unit_norm_classes_mod_squares"]
            and allowed == direct["element_norm_classes_mod_squares"],
            f"s={s}: wrong finite unit image in the direct arithmetic")
    require(len(image) in (1, 4) and sorted(image) == allowed,
            f"s={s}: first map has unclosed norm index")
    actual_dimension = {1: 3, 4: 1}[len(image)]
    index = 2**actual_dimension
    require(direct["unit_norm_index"] == direct["element_norm_index"] == index
            and direct["element_local_character_rank"] == actual_dimension
            == local["rank_with_minus_one_at_s"],
            f"s={s}: first-layer certified index differs from local signs")
    return {"quotient_dimension": actual_dimension, "unit_index": index,
            "signed_unit_image_masks": sorted(image), "local_kernel_masks": allowed,
            "direct_source_sha256": direct["sha256"]}


def close_bound(s, level, local_rank, positive_rank, first_dimension):
    require(positive_rank + 1 == local_rank, f"s={s}, layer {level}: disjoint torsion-sign rank failed")
    permitted = [0] + [i for i in range(1, level + 1) if i != 1 or first_dimension == 3]
    upper_bound = sum(1 if i == 0 else 2 * 3**(i - 1) for i in permitted)
    if local_rank != upper_bound:
        raise UnclosedBounds(
            f"s={s}, layer {level}: local lower bound {local_rank} vs constituent upper bound {upper_bound}")
    return {"layer": level, "rank_lower_from_characters": local_rank,
            "rank_upper_from_simple_factors": upper_bound,
            "simple_conductor_exponents": permitted, "norm_index_on_full_units": 2**local_rank}


def close_family(local, direct):
    require(local["status"] == "SPLIT_QUADRATIC_NORM_CHARACTERS_CHECKED"
            and direct["status"] == "NO_DEFECT_IN_CERTIFIED_RANGE"
            and local["exit_code"] == direct["exit_code"] == 0
            and local["prime_limit_inclusive"] == 1000
            and direct["prime_range_inclusive"] == [3, 1000],
            "unexpected input scope")
    local_primes = [row["s"] for row in local["rows"]]
    require(local_primes == direct["eligible_primes"] and len(set(local_primes)) == 29
            and set(direct["rows"]) == set(map(str, local_primes))
            and not direct["uncertified_primes"] and not direct["unattempted_primes"],
            "the two certified prime ranges differ")

    result = []
    for prime_row in local["rows"]:
        s = prime_row["s"]
        depth = prime_row["last_complete_split_layer"]
        levels = prime_row["layers"]
        require(depth > 0 and [level["layer"] for level in levels] == list(range(depth + 1)),
                f"s={s}: missing completely split layer")
        first = actual_first_layer(s, levels[1], direct["rows"][str(s)])
        dim1 = first["quotient_dimension"]
        finite = [close_bound(s, k, level["rank_with_minus_one_at_s"],
                              level["positive_orbit_rank"], dim1)
                  for k, level in enumerate(levels)]
        chosen = finite[-1]["simple_conductor_exponents"]
        require(all(row["simple_conductor_exponents"] == [i for i in chosen if i <= row["layer"]]
                    for row in finite), f"s={s}: constituent descent differs")
        omit_three = dim1 == 1
        rank_formula = "3^min(k,a) - 2*[k>=1]" if omit_three else "3^min(k,a)"
        result.append({"s": s, "last_complete_split_layer_a": depth,
                       "first_stable_layer": max(chosen),
                       "first_layer_certification": first,
                       "all_completely_split_layers": finite,
                       "all_layers": {"dimension_D_equals_A": rank_formula,
                                      "dimension_B": 0,
                                      "actual_unit_norms_equal_element_norm_units": True},
                       "omits_conductor_3": omit_three})
    require([row["s"] for row in result if row["omits_conductor_3"]]
            == [71, 199, 379, 503, 523, 739, 971],
            "wrong set with absent conductor-three factor")
    return result


def rank_lowering_control(local, direct):
    altered = json.loads(json.dumps(local))
    case = next(row for row in altered["rows"] if row["s"] == 379)
    case["layers"][2]["rank_with_minus_one_at_s"] -= 1
    case["layers"][2]["positive_orbit_rank"] -= 1
    try:
        close_family(altered, direct)
    except UnclosedBounds as exc:
        require(str(exc) == "s=379, layer 2: local lower bound 6 vs constituent upper bound 7",
                "rank-lowering control failed at an unexpected step")
        return {"s": 379, "layer": 2, "original_rank": 7,
                "reduced_rank": 6, "rejected": True, "message": str(exc)}
    raise ValueError("rank-lowering control left a gap but did not fail")
