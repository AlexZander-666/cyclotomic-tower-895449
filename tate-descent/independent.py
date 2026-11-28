"""Compute H0 on the dual and H1 from the ordinary-class extension kernel."""

from itertools import product
from math import prod

ORDERS = (243, 27, 9)
BASIS = ((1, 0, 0), (0, 1, 0), (0, 0, 1))
GROUP = tuple(product(*(range(m) for m in ORDERS)))
STABLE_LAYER = 3
def require(condition, explanation):
    if not condition:
        raise ValueError(explanation)


def diagonal(scale):
    return tuple(tuple(scale * value % modulus for value, modulus in zip(column, ORDERS))
                 for column in BASIS)


def apply(matrix, x):
    a, b, c = x
    return tuple((a * first + b * second + c * third) % modulus
                 for first, second, third, modulus in zip(*matrix, ORDERS))


def add(*matrices):
    return tuple(tuple(sum(entries) % modulus for entries, modulus in zip(zip(*columns), ORDERS))
                 for columns in zip(*matrices))


def compose(left, right):
    return tuple(apply(left, column) for column in right)


def power(matrix, exponent):
    result = BASIS
    while exponent:
        if exponent % 2:
            result = compose(result, matrix)
        matrix = compose(matrix, matrix)
        exponent //= 2
    return result


def contragredient(matrix):
    inverse = power(matrix, 26)
    require(compose(matrix, inverse) == BASIS, "gamma does not have order dividing 27")
    dual = []
    for i in range(3):
        column = []
        for j, modulus in enumerate(ORDERS):
            value, remainder = divmod(inverse[j][i] * modulus, ORDERS[i])
            require(remainder == 0, "incompatible additive orders in the dual pairing")
            column.append(value % modulus)
        dual.append(tuple(column))
    return tuple(dual)


def omega(gamma, layer):
    return add(power(gamma, 3**min(layer, STABLE_LAYER)), diagonal(-1))


def trace(gamma, k, n):
    result = diagonal(3**max(0, n - max(k, STABLE_LAYER)))
    for layer in range(k, min(n, STABLE_LAYER)):
        step = power(gamma, 3**layer)
        result = compose(add(BASIS, step, compose(step, step)), result)
    return result


def join(left, right):
    return frozenset(((a + x) % 243, (b + y) % 27, (c + z) % 9)
                     for a, b, c in left for x, y, z in right)


def image(matrix):
    return frozenset(apply(matrix, x) for x in GROUP)


def log3(order):
    exponent = 0
    while order > 1:
        order, rem = divmod(order, 3)
        require(rem == 0, "group order is not a power of three")
        exponent += 1
    return exponent


def quotient_type(numerator, denominator):
    require(denominator <= numerator, "denominator is outside numerator")
    quotient_order, remainder = divmod(len(numerator), len(denominator))
    require(remainder == 0, "quotient order is not integral")
    torsion = [1]
    for limit in range(1, 6):
        if torsion[-1] == quotient_order:
            break
        multiplication = diagonal(3**limit)
        count = sum(apply(multiplication, x) in denominator for x in numerator)
        count, remainder = divmod(count, len(denominator))
        require(remainder == 0, "torsion count does not descend")
        torsion.append(count)
    ranks = [log3(b) - log3(a) for a, b in zip(torsion, torsion[1:])] + [0]
    require(torsion[-1] == quotient_order and all(a >= b >= 0 for a, b in zip(ranks, ranks[1:])),
            "invalid torsion filtration")
    factors = [3**i for i, (a, b) in enumerate(zip(ranks, ranks[1:]), 1) for _ in range(a - b)]
    require(prod(factors) == quotient_order, "invalid invariant factors")
    return {"invariant_factors": factors, "order": quotient_order,
            "torsion_counts": torsion + [quotient_order] * (6 - len(torsion))}


def calculate(tower, class_extensions, unit_descent):
    require(tower["ideal"]["relations"] == ["243", "27*T", "9*T^2", "T^3+54"],
            "the certified oriented relation ideal differs")
    # C uses the ordered basis e, Te, T^2e with T^3e = -54e.
    gamma_c = ((1, 1, 0), (0, 1, 1), (189, 0, 1))
    gamma_a = contragredient(gamma_c)
    require(power(gamma_c, 9) != BASIS and power(gamma_a, 27) == BASIS,
            "the stable action does not have exact order 27")
    relations_c = [image(omega(gamma_c, j)) for j in range(4)]
    relations_a = [image(omega(gamma_a, j)) for j in range(4)]
    all_elements = frozenset(GROUP)
    layers = {"B": {}, "A": {}}
    for family, local_relations, key in (("B", relations_c, "C_coinvariants"),
                                          ("A", relations_a, "class_groups")):
        for j, relations in enumerate(local_relations):
            kind = quotient_type(all_elements, relations)
            require(kind["invariant_factors"] == tower[key][str(j)]["invariant_factors"],
                    f"incorrect {family} group at layer {j}")
            layers[family][str(j)] = kind

    old_rows = {(row["i"], row["m"]): row["kernel"]
                for row in class_extensions["rows"]}
    rows = []
    for k in range(4):
        for n in range(k + 1, 9):
            target = min(n, STABLE_LAYER)
            norm_c = trace(gamma_c, k, n)
            norm_a = trace(gamma_a, k, n)
            for gamma, relative in ((gamma_c, norm_c), (gamma_a, norm_a)):
                require(compose(relative, omega(gamma, k)) == omega(gamma, n),
                        f"trace telescope failed at {k},{n}")

            # The dual of H0(B_n) is the kernel of norm on C/omega_n C
            # modulo omega_k C. Only the preimages are enumerated in C.
            kernel_c = frozenset(x for x in GROUP if apply(norm_c, x) in relations_c[target])
            h0 = quotient_type(kernel_c, relations_c[k])

            # Ideal extension on A/omega_k A is norm trace into A/omega_n A.
            kernel_a = frozenset(x for x in GROUP if apply(norm_a, x) in relations_a[target])
            h1 = quotient_type(kernel_a, relations_a[k])
            prior = old_rows[k, n]
            require(h1["order"] == prior["order"] and h1["invariant_factors"] == prior["invariant_factors"],
                    f"H1 differs from the certified ideal-extension kernel at {k},{n}")
            require(h0["order"] == h1["order"], f"Tate group sizes disagree at {k},{n}")
            norm_image_order = len(GROUP) // len(kernel_c)
            require(norm_image_order == layers["B"][str(k)]["order"] // h0["order"],
                    f"incorrect relative norm image at {k},{n}")
            # Fixed classes of A_n are a preimage of zero under omega_k;
            # joining the trace image with the target relations gives the extension image.
            action_a = omega(gamma_a, k)
            fixed_a = frozenset(x for x in GROUP if apply(action_a, x) in relations_a[target])
            extension_image = join(image(norm_a), relations_a[target])
            class_cokernel = quotient_type(fixed_a, extension_image)
            require(class_cokernel == h0, f"class fixed-group extension cokernel differs at {k},{n}")
            rows.append({"k": k, "n": n, "d": n - k, "H0": h0, "H1": h1,
                         "H0_class_extension_cokernel": class_cokernel,
                         "norm_image_order": norm_image_order,
                         "unit_dual_norm_matrix": norm_c, "class_extension_matrix": norm_a,
                         "dual_norm_kernel_preimage_order": len(kernel_c),
                         "extension_kernel_preimage_order": len(kernel_a)})

    by_pair = {(row["k"], row["n"]): row for row in rows}
    for n, factors in unit_descent["finite_model"]["fixed_n2_quotient_factors"].items():
        require(by_pair[2, int(n)]["H0"]["invariant_factors"] == factors,
                f"previous level-two norm quotient differs at 2,{n}")
    exceptional = by_pair[2, 6]
    require(exceptional["H0"]["invariant_factors"] == [9, 9, 81] and
            exceptional["H1"]["invariant_factors"] == [9, 27, 27] and
            exceptional["H0"]["order"] == exceptional["H1"]["order"] == 6561,
            "the discriminating sample (2,6) differs")
    saturation = {str(k): min(row["n"] for row in rows if row["k"] == k and row["norm_image_order"] == 1)
                  for k in range(4)}
    require(saturation == {"0": 5, "1": 6, "2": 7, "3": 8}, "the first norm-zero layers differ")
    for row in rows:
        k, n, d = row["k"], row["n"], row["d"]
        same = row["H0"]["invariant_factors"] == row["H1"]["invariant_factors"]
        require(same == (k >= 3 or d <= 3), f"isomorphism boundary differs at {k},{n}")
        if k == 3:
            expected = [3**min(d, e) for e in (2, 3, 5)]
            require(row["H0"]["invariant_factors"] == expected, "stable finite formula differs")
        if k < 3 and n >= saturation[str(k)]:
            require(row["H0"] == layers["B"][str(k)] and row["H1"] == layers["A"][str(k)],
                    f"early-source stable tail incorrectly identified at {k},{n}")

    return {"status": "INDEPENDENT_TATE_DESCENT_CHECKED", "exit_code": 0, "f": 895449,
            "layers": layers, "gamma_C_columns": gamma_c,
            "gamma_A_columns": gamma_a, "pairs": rows, "checked_pair_count": len(rows),
            "first_norm_zero_target_by_source": saturation,
            "type_difference_boundary": "(0<=k<=2 and n>=k+4)",
            "all_pairs_tail": {
                "early_sources": "for k=0,1,2 and n>=k+5, H0=B_k and H1=A_k",
                "stable_sources": "for 3<=k<n, H0 and H1 have factors 3^min(n-k,e), e=2,3,5",
                "justification": "gamma^27=1 on the stable group; every later relative adjacent trace is multiplication by 3"},
            "routes": {
                "H0": "dual finite quotient ker(norm on C/omega_n C)/omega_k(C/omega_n C)",
                "H1": "kernel of actual ideal extension A/omega_k A -> A/omega_n A; checked against the frozen transfer computation",
                "H0_arithmetic_control": "cokernel of the same ideal extension into the fixed subgroup of A/omega_n A"},
            "boundary_2_6": {"H0": exceptional["H0"], "H1": exceptional["H1"]}}
