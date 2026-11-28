#!/usr/bin/env python3
"""Replay the finite horizontal, vertical, and integral coefficient certificates."""

from argparse import ArgumentParser
import json
import os
from pathlib import Path
import re
import subprocess
import sys

HERE = Path(__file__).resolve().parent
# The isolated interpreter omits the script's directory from sys.path.
sys.path.insert(0, str(HERE))

import coefficients
import horizontal
import vertical


def expect(data, name):
    reference = json.loads((HERE / 'expected' / name).read_text())
    if data != reference:
        raise ValueError(f'certificate disagrees with {name}')


def gp_run(gp, source, output, label):
    stdout, stderr = output / f'{label}.stdout', output / f'{label}.stderr'
    with stdout.open('wb') as results, stderr.open('wb') as errors:
        proc = subprocess.run([gp, '-q', '-f', '-s', '128M', str(source)],
                              stdout=results, stderr=errors, timeout=120, check=False)
    (output / f'{label}.exit').write_text(f'{proc.returncode}\n')
    if proc.returncode or stderr.stat().st_size:
        raise RuntimeError(f'{label} failed: {stderr.read_text()}')
    return stdout.read_text()


def gp_vertical(gp, cases, output):
    data = [[row['s'], row['lower_sign_basis']['n']] for row in cases]
    source = output / 'vertical-input.gp'
    source.write_text(f'cases={json.dumps(data)};\n' + (HERE / 'vertical.gp').read_text())
    lines = gp_run(gp, source, output, 'vertical').splitlines()
    if (not lines or not re.fullmatch(r'PARI\|\[\d+, \d+, \d+\]', lines[0])
            or lines[-1] != 'PARI_VERTICAL_CYCLOTOMIC_IDENTITIES_EXACT'):
        raise ValueError('unexpected vertical GP output')
    for line, case in zip(lines[1:-1], cases, strict=True):
        label, payload = line.split('|', 1)
        expected = [case['s'], case['lower_sign_basis']['n'], case['lower_embedded_sparse'],
                    case['upper_sparse'], case['vertical_images_sparse']]
        if label != 'ROW' or json.loads(payload) != expected:
            raise ValueError('vertical GP coefficients differ from the integer quotient')


def main():
    if sys.flags.optimize:
        raise RuntimeError('run the certificate with Python assertions enabled')
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    parser.add_argument('--gp', default=os.environ.get('GP_BIN', 'gp'))
    args = parser.parse_args()
    output = args.output.resolve()
    output.mkdir()

    horizontal_rows = [horizontal.norm_case(*sample) for sample in horizontal.SAMPLES]
    # The frozen JSON encodes sparse pairs as arrays.
    horizontal_rows = json.loads(json.dumps(horizontal_rows))
    expect(horizontal_rows, 'horizontal.json')
    vertical_rows = [vertical.case(*sample, horizontal_rows) for sample in vertical.CASES]
    expect(vertical_rows, 'vertical.json')
    gp_vertical(args.gp, vertical_rows, output)

    actual, model = coefficients.verify_chain(0, 2), coefficients.verify_chain(1, 2)
    expect({'s7_actual_generator_shifts': actual, 'model_with_g_3': model}, 'coefficients.json')
    lifts = gp_run(args.gp, HERE / 'lifts.gp', output, 'lifts')
    if lifts != (HERE / 'expected/lifts.txt').read_text():
        raise ValueError('explicit integer lifts differ from the exact certificate')
    words = [json.loads(row) for row in re.findall(r'INTEGER_WORD=(\[[^]]+\])', lifts)]
    if words != actual['top_class_one_integers']:
        raise ValueError('coefficient model and field products used different exponents')

    report = {
        'status': 'EXACT_FINITE_COHERENT_TAIL_CERTIFICATE_VERIFIED',
        'exit_code': 0,
        'horizontal_parameters': [[r['s'], r['k'], [v['b'] for v in r['parameters']],
                                   r['certified_new_sign_span_dimension']] for r in horizontal_rows],
        'vertical_passages': [[r['s'], r['lower_layer'], r['upper_layer'],
                               r['lower_sign_basis']['basis_dimension'],
                               r['upper_sign_basis']['basis_dimension']] for r in vertical_rows],
        'actual_s7_signed_lift_words': words,
        'finite_coefficient_sequences': [actual['compatible_sequences'], model['compatible_sequences']],
        'nonzero_sequences_requiring_repair_for_01_lifts': [
            actual['nonzero_sequences_whose_zero_one_words_fail_exact_projection'],
            model['nonzero_sequences_whose_zero_one_words_fail_exact_projection']],
    }
    (output / 'receipt.json').write_text(json.dumps(report, indent=2) + '\n')
    print(report['status'])


if __name__ == '__main__':
    main()
