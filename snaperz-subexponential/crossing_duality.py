"""First-passage duality and particle retiming for ordinary Catalan sweeps.

The duality preserves width and elapsed time; it is not a long-power
algorithm. A supplied dual endpoint is required for distant crossing queries.
"""

from collections import Counter

from arithmetic_return_family import inverse_sweep


def catalan(state):
    x, total = tuple(state), 0
    if not x:
        raise ValueError('nonempty Catalan state required')
    for i, a in enumerate(x, 1):
        if type(a) is not int or a < 0:
            raise ValueError('nonnegative integer occupancies required')
        total += a
        if total < i:
            raise ValueError('Catalan prefix inequalities required')
    if total != len(x):
        raise ValueError('mass equal to width required')
    return x


def clock_coordinates(state, time=0):
    """Q_i(t)=t+1-prefix_mass_i, including the pinned final clock."""
    x = catalan(state)
    if type(time) is not int:
        raise ValueError('integer time required')
    total, answer = 0, []
    for a in x:
        total += a
        answer.append(time + 1 - total)
    return tuple(answer)


def advance_clocks(clocks, time):
    """Parallel hold/jump/increment rule, independently of inverse gates."""
    q = tuple(clocks)
    if type(time) is not int or not q or any(type(a) is not int for a in q):
        raise ValueError('integer time and nonempty integer clock vector required')
    x = (time + 1 - q[0],) + tuple(a - b for a, b in zip(q, q[1:]))
    catalan(x)
    answer = []
    for i, value in enumerate(q[:-1]):
        previous = time + 1 if i == 0 else q[i - 1]
        answer.append(value + 1 if value == previous else
                      previous if value == q[i + 1] else value)
    answer.append(q[-1] + 1)
    return tuple(answer)


def _particle_diagonal(x, work):
    n, mass, y = len(x), sum(x), [0] * len(x)
    if work is None:
        work = Counter()
    visits = 0
    for rank in range(1, mass + 1):
        total = 0
        for position, a in enumerate(x):
            total += a
            work['particle_search_coordinates'] += 1
            if total >= rank:
                y[position] += 1
                break
        if rank < mass:
            visits += x[-1]
            x = inverse_sweep(x)
            work['inverse_sweeps'] += 1
            work['inverse_gates'] += n - 1
    return tuple(y), visits


def retiming_word(state, work=None):
    """D on any nonnegative word, including the empty word.

    Width N and mass M are preserved. Construction costs max(M-1,0)
    inverse sweeps, O(N*M) coordinate work; it is not polynomial in
    binary mass. No Catalan condition or period is required.
    """
    x = tuple(state)
    if any(type(a) is not int or a < 0 for a in x):
        raise ValueError('nonnegative integer occupancies required')
    return _particle_diagonal(x, work)[0]


def retiming(state, work=None):
    """D(x) on C_n; also count the first n-1 inverse terminal observations.

    Exactly n-1 inverse sweeps, without period or membership information.
    """
    dual, visits = _particle_diagonal(catalan(state), work)
    return dict(dual=catalan(dual), window_visits=visits)


def crossings_from_supplied_dual_state(state, level):
    """T_i(k)=k-1+prefix_i(y), conditional on y=A^(k-1)D(x).

    This function does not construct or verify that supplied endpoint.
    """
    y = catalan(state)
    if type(level) is not int or level < 1:
        raise ValueError('positive integer level required')
    total, times = level - 1, []
    for a in y:
        total += a
        times.append(total)
    return tuple(times)


def next_crossings(times, level):
    """Advance one crossing level by the proved left-to-right recurrence."""
    a = tuple(times)
    if (type(level) is not int or level < 1 or not a
            or any(type(t) is not int for t in a)):
        raise ValueError('positive integer level and nonempty integer times required')
    catalan((a[0] - level + 1,) + tuple(v - u for u, v in zip(a, a[1:])))
    b, previous = [], level
    for i, value in enumerate(a[:-1]):
        if value == previous - 1:
            following = value + 1
        elif value == previous:
            following = a[i + 1] + 1
        else:
            assert value > previous
            following = value
        b.append(following)
        previous = following
    return tuple(b) + (a[-1] + 1,)


def transpose_interval(source, target, elapsed, visits, work=None):
    """Transform a supplied valid inverse interval into a forward dual interval.

    Does NOT establish target=I^elapsed(source) or discover elapsed/visits.
    Counts use source states, excluding the final endpoint.
    """
    x, z = catalan(source), catalan(target)
    if (len(x) != len(z) or type(elapsed) is not int or elapsed < 0
            or type(visits) is not int or not 0 <= visits <= elapsed):
        raise ValueError('equal widths and valid nonnegative integer interval counts required')
    a, b = retiming(x, work), retiming(z, work)
    correction = b['window_visits'] - a['window_visits']
    dual_visits = visits + correction
    if not 0 <= dual_visits <= elapsed:
        raise ValueError('counts contradict the necessary boundary correction')
    return dict(source=a['dual'], target=b['dual'], elapsed=elapsed,
                visits=dual_visits, parity=dual_visits % 2,
                boundary_correction=correction)
