"""Replay both exact degree-ten unit-character certificates at precision 25."""

import json
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

here = Path(__file__).resolve().parent
sys.path.insert(0, str(here))
from index_one import positive_field
from index_five import run


def main():
    with TemporaryDirectory() as scratch:
        output = Path(scratch)/'index_five.json'
        run(output)
        actual = {'index_one': positive_field(), 'index_five': json.loads(output.read_bytes())}
    expected = json.loads((here/'expected.json').read_bytes())
    if actual != expected:
        raise ArithmeticError('exact degree-ten comparison failed')
    try:
        positive_field(z=1)
    except ArithmeticError as exc:
        if str(exc) != 'unproved split prime or root order':
            raise
    else:
        raise ArithmeticError('wrong 25th root control accepted')
    print(json.dumps({'status':'DEGREE_TEN_UNIT_PROBES_VERIFIED', 'exit_code':0,
                      'unit_rank':9, 'precision':25,
                      'norm_index_one':{'primes':[101], 'det_mod25':19},
                      'norm_index_five':{'primes':[3301,3851], 'det_mod25':24},
                      'wrong_order_root_rejected':True}, sort_keys=True))


if __name__ == '__main__':
    main()
