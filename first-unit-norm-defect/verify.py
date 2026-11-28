#!/usr/bin/env python3
"""Reproduce the finite cubic unit-norm obstruction by two exact routes."""
from argparse import ArgumentParser
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import ideals
import screen


def load(name):
    return json.loads((HERE / 'data' / name).read_text())


def independent(gp, out):
    out.mkdir()
    script = out / 'input.gp'
    script.write_bytes(b'upper=108;\n' + (HERE / 'capitulation.gp').read_bytes())
    run = subprocess.run([gp, '-q', '-f', '-D', 'parisize=128000000', str(script)],
                         capture_output=True, timeout=60, check=False)
    for name, content in (('stdout.log', run.stdout), ('stderr.log', run.stderr),
                          ('exit.txt', f'{run.returncode}\n'.encode())):
        (out / name).write_bytes(content)
    if run.returncode or run.stderr:
        raise RuntimeError(run.stderr.decode())
    return ideals.validate(ideals.collect(run.stdout.decode()))


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    parser.add_argument('--gp', default=os.environ.get('GP_BIN', 'gp'))
    args = parser.parse_args()
    if sys.flags.optimize:
        parser.error('Python assertions must be enabled')
    executable = shutil.which(args.gp)
    if not executable:
        parser.error('PARI/GP executable was not found')
    gp = str(Path(executable).resolve())
    out = args.output.resolve()
    out.mkdir()
    top = out / 'direct'
    top.mkdir()
    rows = [screen.execute(top, s, gp) for s in screen.primes(108)]
    assert rows == load('direct.json')
    other = independent(gp, out / 'independent')
    assert other == load('independent.json')
    prefix = [r['s'] for r in rows[:-1]]
    assert len(prefix) == 13 and all(r['base_class_number'] == r['norm_index'] == 1 for r in rows[:-1])
    last = rows[-1]
    assert last['s'] == other['first_prime'] == 107 and last['norm_index'] == other['first_index'] == 3
    assert last['base_class_number'] == last['upper_class_number'] == 3
    assert [(r['s'], r['base_class_number']) for r in rows] == [
        (r['s'], r['h']) for r in other['quadratic_scan']['rows']]
    report = {
        'status': 'FIRST_VERTICAL_UNIT_NORM_DEFECT_REPRODUCED',
        'exit_code': 0,
        'eligible_earlier_primes': prefix,
        'first_prime': 107,
        'ordinary_class_numbers_at_107': [3, 3],
        'full_signed_unit_norm_coordinate_pairs': last['norms_in_base_signed_coordinates'],
        'first_cubic_integral_unit_norm_index': 3,
        'capitulated_nonzero_classes': len(other['principal_generators']),
        'short_field_element_norm_witness': other['short_field_element_norm_witness'],
    }
    (out / 'receipt.json').write_text(json.dumps(report, indent=2) + '\n')
    print(report['status'])


if __name__ == '__main__':
    main()
