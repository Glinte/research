"""Certify a known prefix uniformly over every Catalan suffix, including empty.

After an isolated sweep of a Catalan prefix its last coordinate is 0 or 1.
Zero makes the boundary gate inactive. A one may absorb an unknown suffix
coordinate, so discard that coordinate from the known prefix. Everything
to its left has already been updated and is independent of that gate.
The remaining prefix is Catalan again. See Round 46 for the induction.
"""

import argparse
import json
from pathlib import Path

from snaperz import sweep


def trimmed_sweep(prefix):
    """One shrinking-prefix step; requires a nonempty Catalan input."""
    out = sweep(prefix)
    if out[-1] == 1:
        return out[:-1]
    if out[-1] != 0:
        raise ValueError('the input must be Catalan')
    return out


def certify_prefix(initial_length, section_returns, *, max_sweeps=1_000_000):
    """Count exact E_16 section visits while at least 16 coordinates are known.

    This is a finite computation with a uniform-tail correctness proof,
    not a fast evaluation of arbitrary long trajectories.
    """
    if (type(initial_length) is not int or initial_length < 16
            or type(section_returns) is not int or section_returns < 1
            or type(max_sweeps) is not int or max_sweeps < 1):
        raise ValueError('positive counts and an initial length of at least 16 required')
    known = [1] * initial_length
    returns = 0
    drops = []
    for time in range(1, max_sweeps + 1):
        # In-place replay of the same scalar gate, retaining only certain cells.
        for i in range(len(known) - 1):
            if known[i] == 1:
                known[i], known[i + 1] = known[i + 1] + 1, 0
            elif known[i] > 1:
                known[i] -= 1
                known[i + 1] += 1
        if known[-1] == 1:
            known.pop()
            drops.append({'sweep': time, 'remaining_length': len(known)})
        elif known[-1] != 0:
            raise AssertionError('a Catalan prefix has last coordinate at most one')
        if len(known) < 16:
            raise ValueError(f'insufficient known prefix after {time} sweeps and {returns} returns')
        if known[:16] == [1] * 16:
            returns += 1
            if returns == section_returns:
                return {'initial_length': initial_length, 'section_returns': returns,
                        'sweeps': time, 'known_length': len(known),
                        'prefix': known, 'discarded_coordinates': drops}
    raise TimeoutError('sweep budget exhausted before the requested section visit')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path,
                        default=Path('results/round46-prefix-certificates.json'))
    args = parser.parse_args()
    root = Path(__file__).resolve().parent
    previous = json.loads((root / 'results/round44-phase69.summary.json').read_text())
    checkpoint = certify_prefix(64, 780)
    if checkpoint['prefix'] != previous['prefix']:
        raise AssertionError('the uniform checkpoint differs from the recovered one')
    print('Uniform checkpoint certificate complete.', flush=True)
    endpoint = certify_prefix(256, 1614)
    target = previous['reflected_section_prefix']
    differences = [[i, a, b] for i, (a, b) in enumerate(zip(endpoint['prefix'], target)) if a != b]
    if not differences:
        raise AssertionError('no uniform obstruction found')
    result = {'checkpoint': checkpoint, 'endpoint': endpoint,
              'first_endpoint_target_difference': differences[0]}
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, indent=2) + '\n')
    print(json.dumps({'checkpoint_sweeps': checkpoint['sweeps'],
                      'checkpoint_known_length': checkpoint['known_length'],
                      'endpoint_sweeps': endpoint['sweeps'],
                      'endpoint_known_length': endpoint['known_length'],
                      'first_difference': differences[0]}, indent=2))


if __name__ == '__main__':
    main()
