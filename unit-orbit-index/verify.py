#!/usr/bin/env python3
"""Replay the finite rank, BNF-index, and stable-model comparisons."""
from argparse import ArgumentParser
import json
import os
from pathlib import Path
import shutil
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import indices
import rank
import tower


def load(name):
    return json.loads((HERE / 'data' / name).read_text())


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    parser.add_argument('--gp', default=os.environ.get('GP_BIN', 'gp'))
    args = parser.parse_args()
    if sys.flags.optimize:
        parser.error('Python assertions must be enabled')
    gp = shutil.which(args.gp)
    if gp is None:
        parser.error('PARI/GP executable was not found')
    gp = str(Path(gp).resolve())
    out = args.output.resolve()
    out.mkdir()

    rank_rows = [rank.exact_layer(*case) for case in rank.CASES]
    assert rank_rows == load('rank.json')
    by_case = {(row['s'], row['k']): row for row in rank_rows}
    certs = load('indices.json')
    index_rows = []
    assert [(row['s'],row['k']) for row in certs] == list(indices.CASES)
    for case, cert in zip(indices.CASES, certs, strict=True):
        s, k = case
        computed = indices.run_one(out / f's{s}-k{k}', by_case[case], gp)
        assert {key: computed[key] for key in cert} == cert
        index_rows.append([s, k, *computed['class_numbers'], computed['generated_with_beta']['index'],
                           computed['generated_with_delta']['index']])

    report = {
        'status': 'FINITE_UNIT_ORBIT_RANKS_AND_INDICES_VERIFIED',
        'exit_code': 0,
        'rank_rows_s_k_total_plus_minus': [[r['s'],r['k'],r['rank_certificate']['overall_rank'],
                                         r['rank_certificate']['base_u_character_rank'],
                                         r['rank_certificate']['relative_beta_over_tau_beta_rank']] for r in rank_rows],
        'index_rows_s_k_hH_hF_beta_delta': index_rows,
        'comparison_895449_k_class_order_full_norm_index': tower.check(load('tower.json')),
    }
    (out / 'receipt.json').write_text(json.dumps(report, indent=2) + '\n')
    print(report['status'])


if __name__ == '__main__':
    main()
