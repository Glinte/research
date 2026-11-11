"""An infinite blind spot for all two-position occupancy/prefix-mass filters.

The certified width-16 seed matches every pair of augmented coordinates
in an initial canonical history. Repeating the seed lifts every pair
match to width 16q. Its entire cycle has terminal zero and head at most
12, so it never reaches the canonical root. It is not erodible.
"""

from itertools import accumulate

from pair_marginal_obstruction import initial_history
from sixteen_section import is_catalan
from snaperz import sweep
from temporal_triple_obstruction import BASE_WIDTH, HORIZON, PERIOD, QUIET_START


SEED_PHASE = 11


def augmented(state):
    return tuple(zip(state, accumulate(state)))


def certificate():
    quiet, state = [], QUIET_START
    for _ in range(PERIOD):
        quiet.append(state)
        state = sweep(state)
    assert state == QUIET_START and len(set(quiet)) == PERIOD
    assert all(is_catalan(x) and x[-2:] == (0,0) for x in quiet)
    assert max(x[0] for x in quiet) == 12
    canonical = initial_history(BASE_WIDTH, HORIZON)
    assert all(x[-1] == 0 for x in canonical[1:])
    seed = quiet[SEED_PHASE]
    target, positives = augmented(seed), list(map(augmented, canonical))
    matches, comparisons = [], 0
    for a in range(BASE_WIDTH):
        for b in range(a, BASE_WIDTH):
            for phase, labels in enumerate(positives):
                comparisons += 1
                if labels[a] == target[a] and labels[b] == target[b]:
                    matches.append((a, b, phase))
                    break
            else:
                raise AssertionError('a pair of augmented coordinates has no canonical match')
    return {'base_width': BASE_WIDTH, 'seed_phase': SEED_PHASE, 'seed': seed,
            'quiet_cycle': quiet, 'quiet_period': PERIOD,
            'canonical_history': canonical, 'canonical_history_horizon': HORIZON,
            'pair_matches': matches, 'pair_comparisons': comparisons,
            'certificate_sweeps': PERIOD+HORIZON,
            'certificate_gate_evaluations': (PERIOD+HORIZON)*(BASE_WIDTH-1),
            'scope': 'every sound static two-position test of (occupancy,prefix mass); full Catalan domain',
            'limitations': ['witnesses are nonerodible',
                            'witnesses miss I_16 for q>1',
                            'no obstruction to three-position features or joint temporal tests']}


def pair_phase(cert, width, first, second):
    """Give the all-ones canonical phase matching a pair at width 16q."""
    base = cert['base_width']
    if (type(width) is not int or width < base or width % base
            or any(type(i) is not int or not 0 <= i < width for i in (first, second))):
        raise ValueError('positive multiple of the base width and valid positions required')
    a, b = sorted((first % base, second % base))
    return next(t for i, j, t in cert['pair_matches'] if (i, j) == (a, b))


if __name__ == '__main__':
    import argparse
    import hashlib
    import json
    from pathlib import Path
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    result = certificate()
    directory = Path(__file__).resolve().parent
    sources = ('sparse_pair_obstruction.py', 'snaperz.py', 'pair_marginal_obstruction.py',
               'temporal_triple_obstruction.py', 'sixteen_section.py')
    result['source_sha256'] = {name: hashlib.sha256((directory/name).read_bytes()).hexdigest()
                              for name in sources}
    args.output.write_text(json.dumps(result, indent=2)+'\n')
