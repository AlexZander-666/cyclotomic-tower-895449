"""Compare the two exact computations in the chosen primitive-root direction."""

MAIN = "d6a900d5a7642b1e6def6d41db5624508d8ace7696b54cd03502d1a2badd060d"
BASE = "e8f84f915936f72147548c7fe9333214395cd3a0475b7e65dcf0296df87dfe14"


def compare(lift, base):
    assert lift["status"] == "EXACT_COHERENT_MIXED_UNIT_VERIFIED"
    assert base["status"] == "COHERENT_BASE_UNITS_VERIFIED"
    lo, mid, hi = base["layers"]
    assert [(row["layer"], row["degree"], row["mod2_rank"], row["bnfcertify"])
            for row in (lo, mid, hi)] == [(0, 1, 0, 1), (1, 3, 2, 1), (2, 9, 8, 1)]
    assert mid["polynomial"] == [1, -3, 0, 1]
    assert all(x == 1 for row in (lo, mid, hi) for x in row["b_absolute_norms"])
    assert list(map(int, lift["k1"]["quadratic_norm_exact"])) == mid["b_orbit"][0] + [0]*3
    assert list(map(int, lift["controls"]["gamma_twist_k1"]["exact_horizontal_norm"])) == mid["b_orbit"][1] + [0]*3
    assert [sum(row[j] for row in mid["b_orbit"]) for j in range(3)] == [0, 0, 0]
    for_6th_degree = [[b, a, (a+sign) % 2] for a, b, sign in mid["b_signed_columns"]]
    assert mid["fundamental_units"] == mid["b_orbit"][:2]
    assert for_6th_degree == lift["k1"]["orbit_signed_exponent_representatives"]
    assert [[v % 2 for v in col] for col in for_6th_degree] == lift["k1"][
        "orbit_on_quadratic_norm_classes_free_then_torsion"]
    assert mid["relative_norm_orbit"] == mid["relative_norm_target_orbit"] == [[1,0,0]]
    assert hi["relative_norm_orbit"] == hi["relative_norm_target_orbit"]
    assert lo["b_orbit"] == [[1]] and lift["k0"]["exact_w0_in_1_sqrt_f"] == ["1","0"]
    return {
        "status": "COHERENT_MIXED_UNIT_AND_BASE_ORIENTATION_MATCH",
        "exit_code": 0,
        "mixed_lift_sha256": MAIN,
        "independent_base_sha256": BASE,
        "gamma_ordered_orbit_in_1_t_t2": mid["b_orbit"],
        "positive_fundamental_basis_inside_sextic": ["-f2", "f1"],
        "norm_orbit_signed_coordinates_in_f1_f2_and_minus_one": for_6th_degree,
        "common_layer0_value": "+1",
        "sextic_lift_layers": [0,1],
        "independent_base_only_layers": [0,1,2],
        "independent_base_quotient_ranks": [0,2,8],
    }
