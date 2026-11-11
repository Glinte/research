"""Certificates for collapse of compositional sweep invariants.

The sweeps at a deeper level act on a suffix while its already removed
prefix is held fixed. These are congruence derivations, NOT trajectories
of the original full-width sweep. See recursive-invariant-obstruction.md.
"""

from arithmetic_return_family import exchange, tail_power
from scalar_counter import _advance
from sixteen_section import is_catalan
from snaperz import sweep


def leading_one_return(state, work=None):
    """Return (F(y), y_0+1), where A^(y_0+1)(1||y)=1||F(y).

    F=E P, with P the tail sweep. This is the actual first-return map
    on the leading-one section, not the ordinary lower-width sweep A.
    """
    state = tuple(state)
    if not is_catalan(state):
        raise ValueError('nonempty Catalan state required')
    return exchange(tail_power(state, 1, work), work), state[0]+1


def context_reduction(state):
    """Reduce a Catalan word to all ones under contextual sweep equality.

    The certificate uses at most n(n-1)/2 smaller-width sweeps and
    n(n-1)(2n-1)/6 local gates. It does not test canonical membership.
    """
    initial = current = tuple(state)
    if not is_catalan(initial):
        raise ValueError('nonempty Catalan state required')
    levels, sweeps, gates = [], 0, 0
    while current:
        elapsed = current[0]-1
        after = list(current)
        for _ in range(elapsed):
            _advance(after)
        after = tuple(after)
        assert after[0] == 1
        levels.append({'before': current, 'sweeps': elapsed, 'after': after})
        sweeps += elapsed
        gates += elapsed*(len(current)-1)
        current = after[1:]
    n = len(initial)
    return {'input': initial, 'target': (1,)*n, 'levels': levels,
            'work': {'sweeps': sweeps, 'gates': gates, 'levels': n,
                     'sweep_bound': n*(n-1)//2,
                     'gate_bound': n*(n-1)*(2*n-1)//6},
            'semantics': 'suffix-context sweeps, not a full-width orbit'}


def verify_context_reduction(certificate):
    """Replay each contextual equality with the independent tuple sweep."""
    current = tuple(certificate['input'])
    if not is_catalan(current):
        raise ValueError('invalid initial Catalan word')
    n, sweeps, gates = len(current), 0, 0
    if tuple(certificate['target']) != (1,)*n or len(certificate['levels']) != n:
        raise ValueError('incorrect target or level count')
    for row in certificate['levels']:
        if tuple(row['before']) != current or row['sweeps'] != current[0]-1:
            raise ValueError('incorrect contextual source or head descent')
        for _ in range(row['sweeps']):
            current = sweep(current)
        if tuple(row['after']) != current or current[0] != 1:
            raise ValueError('incorrect contextual endpoint')
        sweeps += row['sweeps']
        gates += row['sweeps']*(len(current)-1)
        current = current[1:]
        if current and not is_catalan(current):
            raise ValueError('remaining suffix is not Catalan')
    expected = {'sweeps': sweeps, 'gates': gates, 'levels': n,
                'sweep_bound': n*(n-1)//2,
                'gate_bound': n*(n-1)*(2*n-1)//6}
    if current or certificate['work'] != expected:
        raise ValueError('incorrect completion or work accounting')
    assert sweeps <= expected['sweep_bound'] and gates <= expected['gate_bound']
    return expected


def root_block_composition(state):
    """Return the root-block composition, or None if no such factorization."""
    state, parts, at = tuple(state), [], 0
    if any(type(value) is not int or value < 0 for value in state):
        return None
    while at < len(state):
        size = state[at]
        if size < 1 or at+size > len(state) or any(state[at+1:at+size]):
            return None
        parts.append(size)
        at += size
    return tuple(parts)
