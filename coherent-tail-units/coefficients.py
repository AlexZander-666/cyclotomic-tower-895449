"""Exhaust the finite coefficient correction independently of GP."""
import json


def remainder(f, q):
    while f and f.bit_length() >= q.bit_length():
        f ^= q << (f.bit_length() - q.bit_length())
    return f


def quotient_polynomial(d, g):
    return sum(1 << j for j in range(0, d, g))


def bits(n, size):
    return [(n >> i) & 1 for i in range(size)]


def word(coefficients):
    return sum((coefficient % 2) << i for i, coefficient in enumerate(coefficients))


def project(coefficients, d):
    return [sum(coefficients[i::d]) for i in range(d)]


def lift(upper_parity, lower_coefficients):
    d = len(lower_coefficients)
    result = bits(upper_parity, 3 * d)
    for i, lower in enumerate(lower_coefficients):
        correction = lower - sum(result[i::d])
        assert correction % 2 == 0
        result[i] += correction
    assert project(result, d) == lower_coefficients
    assert word(result) == upper_parity
    return result


def sample_generator_shift(k, g):
    if g != 1:
        return g % 3**k
    n, d = 3 ** (k + 1), 3**k
    inverse = pow(7, -1, n)
    return next(e for e in range(d) if pow(2, e, n) in (inverse, n - inverse))


def translated_word(f, d, e):
    modulus = (1 << d) | 1
    return remainder(f ^ (f << e), modulus)


def verify_chain(a, end):
    g, sizes = 3**a, [3**k for k in range(a, end + 1)]
    q = [quotient_polynomial(d, g) for d in sizes]
    crt = []
    shifts = []
    for d, factor, k in zip(sizes, q, range(a, end + 1)):
        mapping = {}
        for candidate in range(1 << d):
            if remainder(candidate, (1 << g) | 1) == 0:
                residue = remainder(candidate, factor)
                assert residue not in mapping
                mapping[residue] = candidate
        assert set(mapping) == set(range(1 << (d - g)))
        crt.append(mapping)
        e = sample_generator_shift(k, g)
        shifts.append(e)
        images = {translated_word(f, d, e) for f in mapping}
        assert len(images) == 1 << (d - g)
        assert all(remainder(v, (1 << g) | 1) == 0 for v in images)
    cases_with_negative = unsigned_failures = 0
    sample = None
    for top in crt[-1]:
        family = [remainder(top, factor) for factor in q]
        assert family[0] == 0
        words = [crt[i][f] for i, f in enumerate(family)]
        coeffs = [[0] * g]
        bad = False
        for i, d in enumerate(sizes[:-1]):
            low, high = words[i : i + 2]
            assert word(project(bits(high, 3*d), d)) == low
            coeffs.append(lift(high, coeffs[-1]))
            bad |= project(bits(high, 3*d), d) != bits(low, d)
            synthetic_high = translated_word(high, 3*d, shifts[i+1])
            synthetic_low = translated_word(low, d, shifts[i])
            assert word(project(bits(synthetic_high, 3*d), d)) == synthetic_low
        assert all(translated_word(w, d, e) == translated_word(f, d, e)
                   for w, f, d, e in zip(words, family, sizes, shifts))
        if top:
            cases_with_negative += any(c < 0 for layer in coeffs for c in layer)
            unsigned_failures += bad
        if top == 1:
            sample = coeffs
    return {
        "initial_layer": a,
        "final_layer": end,
        "dimensions_of_new_parts": [d-g for d in sizes],
        "generator_shifts": shifts,
        "compatible_sequences": len(crt[-1]),
        "nonzero_sequences": len(crt[-1])-1,
        "nonzero_repaired_sequences_using_negative_exponents": cases_with_negative,
        "nonzero_sequences_whose_zero_one_words_fail_exact_projection": unsigned_failures,
        "top_class_one_integers": sample,
    }


def main():
    actual, higher_initial = verify_chain(0, 2), verify_chain(1, 2)
    assert actual["nonzero_sequences"] == actual["nonzero_repaired_sequences_using_negative_exponents"] == 255
    assert higher_initial["nonzero_sequences"] == 63
    assert higher_initial["nonzero_repaired_sequences_using_negative_exponents"] == 63
    assert actual["top_class_one_integers"] == [[0], [-2, 1, 1], [-4,-1,-1,1,1,1,1,1,1]]
    print(json.dumps({"s7_actual_generator_shifts": actual,
                      "model_with_g_3": higher_initial}, indent=2))


if __name__ == "__main__":
    main()
