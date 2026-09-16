"""Recompute the fixed 780/834-return extension hypothesis in two modes.

This is a bounded falsification experiment, not a uniform constructor.
No completed period or supplied pulse count is used by either evaluator.
"""

import argparse
import json
from pathlib import Path
import subprocess
import tempfile

from cut_reflection import certify_transported_cut, reflection, transported_reflection
from sixteen_section import advance, is_catalan


def assess_computed_rows(rows, prefix):
    """Classify freshly computed rows; this does not verify saved trajectories."""
    certificate = certify_transported_cut(prefix, 81)
    outcomes = []
    for row in rows:
        n = row['length']
        x, y = tuple(row['checkpoint']), tuple(row['endpoint'])
        if len(x) != n or len(y) != n or not is_catalan(x) or not is_catalan(y):
            raise ValueError('invalid computed state')
        target = advance(reflection(x), n + 24)
        same_prefix = x[:56] == prefix
        if same_prefix:
            if target != transported_reflection(prefix, x[56:], 81):
                raise AssertionError('transport identity disagrees with full reflection')
        matched = y == target
        outcomes.append({
            'length': n,
            'checkpoint_sweeps': row['checkpoint_sweeps'],
            'bridge_sweeps': row['bridge_sweeps'],
            'recovered_prefix': same_prefix,
            'target_prefix_at_endpoint': y[:56] == certificate['final_prefix'],
            'reflection_bridge': matched,
            'return_multiple': (2 * row['checkpoint_sweeps'] + row['bridge_sweeps']
                                + n - 26) if matched else None,
        })
    return {
        'first_length': outcomes[0]['length'],
        'last_length': outcomes[-1]['length'],
        'literal_and_formula_identical': True,
        'section_returns_per_mode': 1614 * len(outcomes),
        'recovered_prefix_lengths': [o['length'] for o in outcomes if o['recovered_prefix']],
        'reflection_bridge_lengths': [o['length'] for o in outcomes if o['reflection_bridge']],
        'outcomes': outcomes,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--first-length', type=int, default=57)
    parser.add_argument('--last-length', type=int, default=160)
    parser.add_argument('--output', type=Path, default=Path('results/round46-bridge.jsonl'))
    args = parser.parse_args()
    if not 57 <= args.first_length <= args.last_length <= 512:
        parser.error('require 57 <= first-length <= last-length <= 512')
    root = Path(__file__).resolve().parent
    with tempfile.TemporaryDirectory(prefix='snaperz-bridge-') as tmp:
        binary = str(Path(tmp) / 'bridge')
        subprocess.run(['g++', '-O3', '-std=c++17', '-Wall', '-Wextra', '-Werror',
                        str(root / 'bridge_extension.cpp'), '-o', binary], check=True)
        cmd = [binary, str(args.first_length), str(args.last_length)]
        formula = subprocess.run(cmd, check=True, capture_output=True, timeout=120).stdout
        print('Formula evaluation complete.', flush=True)
        literal = subprocess.run(cmd + ['--literal'], check=True, capture_output=True,
                                 timeout=120).stdout
        if formula != literal:
            raise AssertionError('independent section computations disagree')
    rows = [json.loads(line) for line in formula.splitlines()]
    if [row['length'] for row in rows] != list(range(args.first_length, args.last_length + 1)):
        raise AssertionError('missing length records')
    prefix = tuple(json.loads((root / 'results/round44-phase69.summary.json').read_text())['prefix'])
    summary = assess_computed_rows(rows, prefix)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_bytes(formula)
    args.output.with_suffix('.summary.json').write_text(json.dumps(summary, indent=2) + '\n')
    print(json.dumps({key: value for key, value in summary.items() if key != 'outcomes'}, indent=2))


if __name__ == '__main__':
    main()
