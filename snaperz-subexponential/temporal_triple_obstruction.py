"""Finite certificate for exponentially many eternal triple-filter survivors.

At width 16q, independently phase q copies of the certified quiet cycle.
Every consecutive triple is witnessed within the first 178 sweeps of the
canonical all-ones history. All 34^q words stay in this family forever.
The all-width argument is in temporal-filter-survival.md.
"""

from eroding_prefix import ErasureClassifier
from pair_marginal_obstruction import canonical_cycle, initial_history
from sixteen_section import is_catalan
from snaperz import sweep


BASE_WIDTH = 16
PERIOD = 34
HORIZON = 178
QUIET_START = (1,)*9+(3, 1, 3, 0, 0, 0, 0)
ERODIBLE_PAIR_START = (4, 0, 0, 0)*2+(2, 0)+(4, 0, 0, 0)


def certificate():
    quiet, state = [], QUIET_START
    for _ in range(PERIOD):
        quiet.append(state)
        state = sweep(state)
    assert state == QUIET_START and len(set(quiet)) == PERIOD
    assert all(is_catalan(x) and x[-2:] == (0, 0) for x in quiet)
    assert max(x[0] for x in quiet) == 12
    canonical = initial_history(BASE_WIDTH, HORIZON)
    assert all(x[-1] == 0 for x in canonical[1:])

    internal, across = [], []
    for x in quiet:
        internal.append([next(t for t, b in enumerate(canonical) if b[i:i+3] == x[i:i+3])
                         for i in range(BASE_WIDTH-2)])
        across.append([
            next(t for t, b in enumerate(canonical) if (b+b)[14:17] == (0, 0, x[0])),
            next(t for t, b in enumerate(canonical) if (b+b)[15:18] == (0, x[0], x[1])),
        ])
    return {'base_width': BASE_WIDTH, 'quiet_start': QUIET_START, 'quiet_period': PERIOD,
            'maximum_quiet_head': 12,
            'canonical_history_horizon': HORIZON, 'quiet_cycle': quiet,
            'internal_triple_match_phases': internal, 'boundary_triple_match_phases': across,
            'certificate_sweeps': PERIOD+HORIZON,
            'certificate_gate_evaluations': (PERIOD+HORIZON)*(BASE_WIDTH-1)}


def phase_word(phases, quiet_cycle=None):
    phases = tuple(phases)
    if not phases or any(type(t) is not int or not 0 <= t < PERIOD for t in phases):
        raise ValueError('nonempty list of phases in 0,...,33 required')
    if quiet_cycle is None:
        quiet_cycle = certificate()['quiet_cycle']
    return sum((tuple(quiet_cycle[t]) for t in phases), ())


def erodible_pair_certificate():
    """A finite erodible cycle passing every sound adjacent-pair filter."""
    orbit = canonical_cycle(14)
    foreign, state = [], ERODIBLE_PAIR_START
    for _ in range(32):
        foreign.append(state)
        state = sweep(state)
    assert state == ERODIBLE_PAIR_START and len(set(foreign)) == 32
    assert not set(foreign) & set(orbit)
    matches = [[next(t for t, y in enumerate(orbit) if y[i:i+2] == x[i:i+2])
                for i in range(13)] for x in foreign]
    eraser = ErasureClassifier(max_states=10000)
    core, depth = eraser.classify(ERODIBLE_PAIR_START)
    assert core == 0
    return {'width': 14, 'start': ERODIBLE_PAIR_START, 'foreign_period': len(foreign),
            'canonical_period': len(orbit), 'foreign_cycle': foreign,
            'adjacent_pair_match_phases': matches, 'erasure_time': depth,
            'root_sweeps': len(orbit), 'foreign_sweeps': len(foreign),
            'orbit_gate_evaluations': (len(orbit)+len(foreign))*13,
            'erasure_work': eraser.statistics()}
