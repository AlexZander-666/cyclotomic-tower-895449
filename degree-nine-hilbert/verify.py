"""Compute oriented degree-nine ideal, sign, and local Hilbert matrices exactly."""

from argparse import ArgumentParser
from fractions import Fraction
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
DATA = HERE / "data"
sys.path.insert(0, str(HERE))
from algebra import Ring, bits, evaluate, square_bit
from controls import phi_controls, residue_2_controls, negative_controls
sys.path.pop(0)

SAMPLES = (379, 107)
POLYNOMIAL = [1, 9, 0, -30, 0, 27, 0, -9, 0, 1]
D = 9


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


field = Ring(POLYNOMIAL)
zero = [0]*D
ones = [1]*D


def execute(out, label, source, sentinel, gp):
    folder = out / label
    folder.mkdir()
    program, stdout, stderr, exit_file = (folder / name for name in ("input.gp", "stdout", "stderr", "exit"))
    program.write_text(source)
    frozen = (DATA / f"{label}.stdout").read_bytes()
    if gp:
        with stdout.open("xb") as output, stderr.open("xb") as errors:
            proc = subprocess.run([gp, "-q", "-f", "-s", "128M", program.name], cwd=folder,
                                  stdout=output, stderr=errors, timeout=120, check=False)
        status = proc.returncode
    else:
        stdout.write_bytes(frozen)
        stderr.write_bytes(b"")
        status = 0
    exit_file.write_text(f"{status}\n")
    assert status == 0 and stderr.read_bytes() == b"" and stdout.read_bytes() == frozen
    lines = stdout.read_text().splitlines()
    assert lines[-1] == sentinel
    return [json.loads(line.split("|", 1)[1]) for line in lines[:-1]], {
        path.name: digest(path) for path in (program, stdout, stderr, exit_file)
    }


def sign_in(value, left, right):
    a = b = 0
    for c in reversed(value):
        values = (a*left, a*right, b*left, b*right)
        a, b = min(values)+c, max(values)+c
    return int(a > 0) - int(b < 0)


def root_intervals():
    points = [Fraction(j,64) for j in range(-128,129)]
    values = [evaluate(POLYNOMIAL, q) for q in points]
    assert all(values)
    cells = [(l,r) for l,r,a,b in zip(points[:-1],points[1:],values[:-1],values[1:]) if a*b<0]
    assert len(cells) == D
    return cells


def signs(value, cells):
    result = []
    for left, right in cells:
        left_positive = evaluate(POLYNOMIAL,left) > 0
        for _ in range(256):
            sign = sign_in(value,left,right)
            if sign:
                result.append(int(sign<0))
                break
            center = (left+right)/2
            f_center = evaluate(POLYNOMIAL,center)
            assert f_center
            if (f_center>0) == left_positive:
                left = center
            else:
                right = center
        else:
            raise ValueError("unresolved real sign")
    return result


def scaled_pow(value, n, mod):
    result = field.one
    while n:
        if n % 2:
            result = [a % mod for a in field.mul(result,value)]
        n //= 2
        value = [a % mod for a in field.mul(value,value)]
    return result


def parameter(value):
    residue = scaled_pow(value,511,4)
    even = [a-b for a,b in zip(residue,field.one)]
    assert all(a % 2 == 0 for a in even)
    return [a//2 % 2 for a in even]


def trace(value):
    terms = [scaled_pow(value,2**j,2) for j in range(D)]
    total = [sum(column)%2 for column in zip(*terms)]
    assert total[1:] == [0]*(D-1)
    return total[0]


def dot(a,b):
    return sum(x*y for x,y in zip(a,b)) % 2


def add(a,b):
    return [x^y for x,y in zip(a,b)]


def action(rows, vector):
    return [dot(row, vector) for row in rows]


def basis(vectors):
    result, span = [], {0}
    for v in vectors:
        mask = bits(v)
        if mask not in span:
            result.append(v)
            span |= {a ^ mask for a in span}
    return result


def admissible_root_lift(r, s):
    f = evaluate(POLYNOMIAL,r)
    derivative = evaluate([j*c for j,c in enumerate(POLYNOMIAL) if j],r)
    assert f % s == 0
    lift = r+s*((-f//s)*pow(derivative,-1,s) % s)
    assert evaluate(POLYNOMIAL,lift) % (s*s) == 0
    return lift


def conjugates():
    cheb = [field.reduce([2]),field.x]
    for _ in range(2,27):
        cheb.append([a-b for a,b in zip(field.mul(field.x,cheb[-1]),cheb[-2])])
    assert cheb[9] == field.reduce([-1])
    return [cheb[pow(4,j,27)] for j in range(D)]


def abs_norm(value, orbit):
    result = field.one
    for t in orbit:
        result = field.mul(result,field.eval(value,t))
    assert result[1:] == [0]*(D-1)
    return result[0]


def sample_data(s, roots, pi, initial_hnf, ideal_basis, orbit, normalizers, cells):
    assert len(set(roots)) == D and roots[0] == min(roots) and abs_norm(pi,orbit) == s
    assert all(evaluate(POLYNOMIAL,r) % s == 0 for r in roots)
    assert [(r**4-4*r*r+2) % s for r in roots] == roots[1:]+roots[:1]
    assert evaluate(pi,roots[0]) % s == 0
    unit = normalizers[tuple(signs(pi,cells))]
    positive = field.mul(unit,pi)
    assert signs(positive,cells) == zero
    generators = [field.eval(positive,orbit[-i % D]) for i in range(D)]
    c = [parameter(generator) for generator in generators]
    assert all(trace(row) == 1 for row in c)
    q_hnf = []
    R = []
    adjusted_diagonal_residues = []
    for i,r in enumerate(roots):
        assert abs_norm(generators[i],orbit) == s and signs(generators[i],cells) == zero
        H = [[s]+[0]*(D-1)]
        for j,v in enumerate(ideal_basis[1:],1):
            H.append([(-evaluate(v,r))%s]+[int(k==j) for k in range(1,D)])
        q_hnf.append(H)
        row = [evaluate(generator,r)%s for generator in generators]
        assert row[i]==0 and all(u for j,u in enumerate(row) if j!=i)
        lifted = admissible_root_lift(r,s)
        value = evaluate(generators[i],lifted)
        assert value % s == 0 and value % (s*s) != 0
        diagonal_residue = (-3*(value//s)) % s
        adjusted_diagonal_residues.append(diagonal_residue)
        R.append([square_bit(u if j!=i else diagonal_residue,s) for j,u in enumerate(row)])
    assert initial_hnf == q_hnf[0]
    assert all(R[i][j] == R[0][(j-i)%D] for i in range(D) for j in range(D))
    C = [[trace(field.mul(a,b)) for b in c] for a in c]
    assert all(R[i][j]^R[j][i] == (i==j)^C[i][j] for i in range(D) for j in range(D))

    b_values = [square_bit(-r,s) for r in roots]
    A = [(b_values[i:]+b_values[:i]) for i in range(D)] + [ones]
    all_vectors = [list(u) for u in product(range(2),repeat=D)]
    M = [v for v in all_vectors if all(dot(v,row)==0 for row in A)]
    missing = basis(M)
    phi3 = [v for v in all_vectors if add(add(v,v[1:]+v[:1]),v[2:]+v[:2]) == zero]
    if s == 379:
        assert len(basis(A)) == 7 and len(missing) == 2 and M == phi3
    if s == 107:
        assert len(basis(A)) == 9 and not missing
    assert all(action(C,v) == zero for v in M)
    images = [action(R,v) for v in missing]
    assert all(v in M for v in images) and len(basis(images)) == len(missing)
    wrong = [row.copy() for row in R]
    asymmetric = next((i,j) for i in range(D) for j in range(i+1,D) if R[i][j]!=R[j][i])
    a,b = asymmetric
    wrong[a][b] ^= 1
    assert sum((wrong[i][j]^wrong[j][i]) != ((i==j)^C[i][j]) for i in range(D) for j in range(D)) == 2
    wrong2 = [[int(i!=j)*C[i][j] for j in range(D)] for i in range(D)]
    assert sum(R[i][i]^R[i][i] != C[i][i] for i in range(D)) == D
    assert all(R[i][j]^R[j][i] == wrong2[i][j] for i in range(D) for j in range(D))

    return {"s":s,"directed_residue_roots":roots,"raw_cubic_generator":pi,"normalizing_unit":unit,
            "totally_positive_generator_columns":generators, "prime_hnf_columns_in_integral_basis":q_hnf,
            "dyadic_parameters_low_first":c,"trace_pairing_C_rows":C,"hilbert_R_rows":R,
            "diagonal_tame_residues":adjusted_diagonal_residues,"minus_t_nonsquare_bits":b_values,
            "unit_local_image_rank":len(basis(A)),"positive_unit_local_image_rank":len(basis(A[:-1])),
            "missing_basis_columns":missing,"R_images_of_missing_basis_columns":images,
            "restricted_R_rank":len(basis(images)),"asymmetric_pair_indices":list(asymmetric),
            "asymmetric_pair_bits":[R[a][b],R[b][a]],"single_upper_bit_flip_mismatches":2,
            "forget_I_mismatches":D}


def write_json(path, data):
    tmp = path.with_suffix(".pending")
    tmp.write_text(json.dumps(data,indent=2,sort_keys=True)+"\n")
    tmp.rename(path)


def run(out, gp):
    out.mkdir(parents=True,exist_ok=False)
    cells = root_intervals()
    orbit = conjugates()
    b_units = [[-x for x in v] for v in orbit]
    assert all(abs_norm(b,orbit)==1 for b in b_units)
    sign_rows = [signs(v,cells) for v in b_units]
    c_rows = [parameter(v) for v in b_units]
    assert len(basis(sign_rows)) == len(basis(c_rows)) == D-1
    assert all(not trace(v) for v in c_rows)
    assert len(basis(c_rows+[parameter(field.reduce([-1]))])) == D
    assert all(dot(a,b) == trace(field.mul(c,d)) for a,c in zip(sign_rows,c_rows) for b,d in zip(sign_rows,c_rows))
    normalizers = {tuple(zero): field.one}
    for unit, sign in zip(b_units,sign_rows):
        normalizers |= {tuple(add(known,sign)):field.mul(u,unit) for known,u in normalizers.items()}
    assert len(normalizers) == 2**(D-1)

    raw, evidence = execute(out,"base","samples="+json.dumps(SAMPLES)+";\n"+(HERE/"base.gp").read_text(),
                            "CERTIFIED_DEGREE_NINE_CUBIC_TOWER_INPUTS", gp)
    assert raw[0] == [2,15,4]
    cert,classnum,polynomial,ideal_basis,dyadic_prime = raw[1]
    assert (cert,classnum,polynomial,dyadic_prime) == (1,1,POLYNOMIAL,[1,D])
    result = [sample_data(*row,ideal_basis,orbit,normalizers,cells) for row in raw[2:]]
    assert [row["s"] for row in result] == list(SAMPLES)
    payload = [[row["s"],row["directed_residue_roots"],row["totally_positive_generator_columns"]] for row in result]
    source = f"polynomial={json.dumps(POLYNOMIAL)}; samples={json.dumps(payload)};\n"+(HERE/"hilbert.gp").read_text()
    verified, extra = execute(out,"hilbert",source,"LOCAL_HILBERT_SYMBOLS_AND_DIRECTED_PRINCIPAL_IDEALS_VERIFIED", gp)
    for row,(s,H,C,T,R) in zip(result,verified,strict=True):
        assert s == row["s"] and H == row["prime_hnf_columns_in_integral_basis"]
        assert C == row["trace_pairing_C_rows"]
        assert R == row["hilbert_R_rows"] and T == [[r if i!=j else 0 for j,r in enumerate(a)] for i,a in enumerate(R)]
        row["exact_gp_nfhilbert_crosscheck"] = True
        print(f"s={s}: nine exact HNFs; unit image rank {row['unit_local_image_rank']}; "
              f"missing rank {len(row['missing_basis_columns'])}, restricted R rank {row['restricted_R_rank']}",flush=True)
    matrix_data = {"base_bnfcertify":cert, "base_class_number":classnum,
                   "base_power_basis_low_first":polynomial, "pari_integral_basis_low_first":ideal_basis,
                   "dyadic_prime_e_f":dyadic_prime, "b_orbit_real_sign_rows":sign_rows,
                   "b_orbit_dyadic_param_rows":c_rows, "raw":{"base":evidence,"hilbert":extra},
                   "samples":result}
    assert matrix_data == json.loads((DATA/"matrices.json").read_text())
    controls = {"self_dual_components":phi_controls(), "dyadic_primary":residue_2_controls(),
                "negative_controls":negative_controls()}
    assert controls == json.loads((DATA/"finite-controls.json").read_text())
    write_json(out/"matrices.json", matrix_data)
    write_json(out/"controls.json", controls)
    write_json(out/"receipt.json", {
        "status":"DEGREE_NINE_HILBERT_MATRIX_REPRODUCED","exit_code":0,
        "sample_count":len(result),"pari_transcripts_regenerated":2 if gp else 0,
        "frozen_matrix_data_sha256":digest(DATA/"matrices.json"),
        "frozen_finite_controls_sha256":digest(DATA/"finite-controls.json"),
        "scope":"Finite degree-nine matrices at 379 and 107, with exact local symbols."
    })
    print("DEGREE_NINE_HILBERT_MATRIX_REPRODUCED")


if __name__ == "__main__":
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path,required=True,help="A new output directory")
    parser.add_argument("--gp",help="Optional PARI/GP 2.15.4 executable for recertification")
    args=parser.parse_args()
    gp=args.gp
    if gp and "/" in gp:
        gp=str(Path(gp).resolve())
    run(args.output.resolve(),gp)
