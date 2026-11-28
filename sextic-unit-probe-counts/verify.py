"""Replay the full finite rank distribution and a one-prime sextic residue example."""

import json
from pathlib import Path
import sys

# Admit only the two modules bundled next to the isolated entry point.
sys.path.insert(0, str(Path(__file__).resolve().parent))
from count import MODULES, check_model
from examples import prime_orbit


def main():
    folder = Path(__file__).resolve().parent
    expected = json.loads((folder / 'expected.json').read_bytes())
    models = {name: check_model(name, blocks) for name, blocks in MODULES.items()}
    actual = {'models': models, 's7': prime_orbit(7, 127, 9)}
    # Convert tuples to their JSON representation for the archived-data comparison.
    if actual['s7']['rank'] != 5 or json.loads(json.dumps(actual)) != expected:
        raise ArithmeticError('exact finite comparison failed')
    try:
        prime_orbit(7, 127, 1)
    except ArithmeticError as exc:
        if str(exc) != 'invalid splitting basis':
            raise
    else:
        raise ArithmeticError('wrong-order root control was accepted')
    print(json.dumps({'status': 'SEXTIC_UNIT_PROBE_COUNTS_CHECKED', 'exit_code': 0,
                      'finite_model': actual, 'wrong_order_root_rejected': True},
                     indent=2, sort_keys=True))


if __name__ == '__main__':
    main()
