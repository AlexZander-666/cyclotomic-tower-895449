"""Replay four finite cubic-conductor unit norm cases over Q(sqrt(2))."""

from argparse import ArgumentParser
from fractions import Fraction
import json
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from checks import check, cubic_period, is_prime, read_output, screen
from short241 import ONE, ZERO, det, times_poly, verify


def run_gp(gp, filename, variables):
    source = variables + (HERE / filename).read_text()
    out = subprocess.run([gp, '-q', '-f', '-s', '128M'], input=source,
                         capture_output=True, text=True, timeout=120)
    if out.returncode or out.stderr:
        raise ArithmeticError(f'{filename} failed: {out.stderr}')
    return out.stdout


def short_ideal(case):
    ell = case['ell']
    root = case['roots_sqrt2'][0]
    cubic = case['certified_cubic_polynomial_low_first']
    assert cubic_period(ell)[0] == cubic
    raw = case['upper_multiplier_tower_coef_low_first_cubic_then_sqrt2']
    alpha = [tuple(map(Fraction, pair)) for pair in raw]
    basis = [[ONE if i==j else ZERO for j in range(3)] for i in range(3)]
    matrix = list(zip(*(times_poly(alpha,v,cubic) for v in basis),strict=True))
    trace = tuple(sum(matrix[i][i][j] for i in range(3)) for j in (0,1))
    minors = [det([[matrix[i][i],matrix[i][j]],[matrix[j][i],matrix[j][j]]])
              for i,j in ((0,1),(0,2),(1,2))]
    second = tuple(sum(v[i] for v in minors) for i in (0,1))
    norm = det(matrix)
    assert all(v.denominator==1 for coeff in (trace,second,norm) for v in coeff)
    a,b = map(int,norm)
    assert abs(a*a-2*b*b)==ell and (a+b*root)%ell==0 and (a-b*root)%ell!=0
    return {'relative_trace':list(map(int,trace)), 'relative_second_coefficient':list(map(int,second)),
            'relative_norm': [a,b], 'signed_absolute_norm':a*a-2*b*b,
            'other_prime_residue':(a-b*root)%ell}


def verify_gp(gp,cases):
    for case in cases:
        ell = case['ell']
        cubic = case['certified_cubic_polynomial_low_first']
        root = case['roots_sqrt2'][0]
        ideal_stdout = run_gp(gp,'ideal.gp',f'ell={ell}; root={root}; certprec=100;\n')
        ideal = read_output(ideal_stdout.encode(),ell)
        assert all(v==ideal[k] for k,v in case.items() if k in ideal)
        units_stdout = run_gp(gp,'units.gp',f's={ell}; hpoly={cubic};\n')
        lines = units_stdout.splitlines()
        assert lines[-1] == 'SQRT2_UNIT_NORM_CERTIFIED'
        units = {k.lower():json.loads(v) for k,v in (line.split('|',1) for line in lines[:-1])}
        index,exponents = check(ell,cubic,units)
        assert index == case['vertical_unit_norm_index']
        assert exponents == case['unit_norms_in_epsilon_coordinates']


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--gp', help='also replay the two PARI/GP 2.15.4 certifications')
    args = parser.parse_args()
    data = json.loads((HERE/'expected.json').read_bytes())
    cases = data['cases']
    expected = {79:3,103:3,223:3,241:1}
    assert {row['ell']:row['vertical_unit_norm_index'] for row in cases} == expected
    through = data['screening_limit']
    hits = [screen(ell) for ell in range(7,through+1,3) if is_prime(ell)]
    hits = [hit for hit in hits if hit['passes_split_cube_screen']]
    assert [hit['ell'] for hit in hits] == list(expected)
    for hit,case in zip(hits,cases,strict=True):
        assert all(v==case[k] for k,v in hit.items() if k in case)
    ideals = {case['ell']:short_ideal(case) for case in cases[:-1]}
    good = verify()
    assert good['relative_norm'] == [1,1] and good['conductor'] == 241
    if args.gp:
        verify_gp(args.gp,cases)
    print(json.dumps({'status':'SPLIT_CUBE_CONDUCTOR_PREFIX_VERIFIED','exit_code':0,
                      'screened_through':through,'norm_indices':expected,
                      'least_in_prefix':{'index_1':241,'index_3':79},
                      'short_non_surjectivity_certificates':ideals,
                      'short_surjectivity_certificate':good,
                      'both_GP_routes_run':bool(args.gp)},sort_keys=True))


if __name__ == '__main__':
    main()
