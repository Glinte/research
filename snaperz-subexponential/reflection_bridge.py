"""The contact reversor as a forward particle diagonal.

On C_n, D=A^(n-1)K=U F. U is the positive suffix triangle and F is
the original contact conjugator. See reflection-bridge.md for the proof.
No orbit search or period information is used here.
"""

from collections import Counter

from crossing_duality import catalan
from snaperz import sweep


def _word(state):
    x = tuple(state)
    if any(type(a) is not int or a < 0 for a in x):
        raise ValueError('nonnegative integer occupancies required')
    return x


def suffix_triangle(state, work=None):
    """U: forward sweeps on the last 2,3,...,N cells, in that order.

    This gate word acts on every nonnegative word, including the empty one.
    Exactly N(N-1)/2 local gates are charged, including idle gates.
    """
    x = _word(state)
    work = Counter() if work is None else work
    for start in range(len(x) - 2, -1, -1):
        x = x[:start] + sweep(x[start:])
        work['triangle_rows'] += 1
        work['triangle_gates'] += len(x) - start - 1
    return x


def tail_suffix_triangle(state, work=None):
    """S=id_head x U on the tail; also defined on the empty word."""
    x = _word(state)
    return x[:1] + suffix_triangle(x[1:], work)


def contact_reflection_diagonal(state, work=None):
    """K on C_n, with the empty word admitted for recursive identities.

    Sample particle n-t in A^t x, for t=0,...,n-1. This uses exactly
    n-1 forward sweeps and O(n^2) coordinate work, with no contact recursion.
    It is an independent constructor, not a speedup over the old K.
    """
    x = _word(state)
    if not x:
        return ()
    x = catalan(x)
    work = Counter() if work is None else work
    n, answer = len(x), [0] * len(x)
    for time in range(n):
        rank, total = n - time, 0
        for position, a in enumerate(x):
            total += a
            work['particle_search_coordinates'] += 1
            if total >= rank:
                answer[position] += 1
                break
        if time < n - 1:
            x = sweep(x)
            work['forward_sweeps'] += 1
            work['forward_gates'] += n - 1
    return tuple(answer)
