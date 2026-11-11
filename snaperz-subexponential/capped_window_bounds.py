"""Sharp bounds on low-occupancy intervals in the sixteen-cell suspension.

The known universal response supplies the proof. No queried-width orbit
is used to construct the bounds. See capped-window-bounds.md.
"""

from collections import deque
from functools import lru_cache
from itertools import product

from bounded_three import _chi
from cubic_boolean_invariants import second_color
from section_prefix_recognizer import section_membership
from sixteen_section import certify_prefix_identity
from snaperz import sweep


def longest_true(bits):
    best = run = 0
    for bit in bits:
        run = run+1 if bit else 0
        best = max(best, run)
    return best


@lru_cache(maxsize=1)
def window_certificate():
    response = certify_prefix_identity()
    autonomous, state = [], (1,)*16
    for time in range(436):
        autonomous.append(state)
        if time < 435:
            state = sweep(state)
    affine = tuple(tuple(tuple(pair) for pair in row)
                   for row in response['affine_trace'][:16])
    assert affine[15] == ((1, 16),)+((0, 0),)*15
    assert all(k >= 0 for row in affine for k, _ in row)
    minima = tuple(max(k+b for k, b in row) for row in affine[:15])
    records = []
    for cap in range(1, 17):
        # After the last high-head expansion phase, exactly cap-1 good
        # prefix states precede U. The next section is always bad.
        word = ((True,)*(cap-1)
                +tuple(max(x) <= cap for x in autonomous)
                +tuple(value <= cap for value in minima))
        records.append(dict(cap=cap, bound=longest_true(word), comparison_bits=word))
    return dict(autonomous=tuple(autonomous), affine=affine, bounds=tuple(records),
                construction_autonomous_sweeps=435,
                dependency_certificate_isolated_sweeps=response['isolated_sweeps'],
                dependency_certificate_affine_steps=len(response['affine_trace'])-1)


def window_bound(cap):
    if type(cap) is not int or not 1 <= cap <= 16:
        raise ValueError('an integer cap from one through sixteen is required')
    return window_certificate()['bounds'][cap-1]['bound']


def first_cap_exit(state, cap, work=None):
    """Exact first global-cap exit on I_16, in at most window_bound(cap) sweeps.

    Returns endpoint, physical time, and pre-sweep terminal visits. This
    short literal calculation is not a long-jump counting algorithm.
    """
    bound = window_bound(cap)
    state = tuple(state)
    if section_membership(state)['status'] != 'in_suspension':
        raise ValueError('membership in the sixteen-cell suspension is required')
    if work is None:
        work = {}
    visits, elapsed = 0, 0
    while max(state) <= cap:
        if elapsed == bound:
            raise AssertionError('proved cap window exhausted without exit')
        visits += state[-1]
        state = sweep(state)
        elapsed += 1
        work['literal_sweeps'] = work.get('literal_sweeps', 0)+1
        work['literal_gates'] = work.get('literal_gates', 0)+len(state)-1
    return dict(endpoint=state, elapsed=elapsed, terminal_visits=visits,
                terminal_parity=visits % 2, proved_upper_bound=bound)


def color_dag(*, joint=False):
    """Small cap-three prefix graph and a strictly decreasing path rank.

    With chi alone use six cells; with chi=eta=0 use four. Every legal
    old right neighbour 0..3 is included, with the final gate executed.
    """
    width = 4 if joint else 6
    vertices = tuple(x for x in product(range(4), repeat=width)
                     if not _chi(*x[:3]) and (not joint or not second_color(x))
                     and all(sum(x[:j]) >= j for j in range(1, width+1)))
    lookup = {x: i for i, x in enumerate(vertices)}
    rows = tuple(tuple(sorted({lookup[y] for b in range(4)
                              if (y := sweep(x+(b,))[:-1]) in lookup}))
                 for x in vertices)
    indegree = [0]*len(vertices)
    for row in rows:
        for target in row:
            indegree[target] += 1
    queue = deque(i for i, degree in enumerate(indegree) if degree == 0)
    order = []
    while queue:
        source = queue.popleft()
        order.append(source)
        for target in rows[source]:
            indegree[target] -= 1
            if not indegree[target]:
                queue.append(target)
    assert len(order) == len(vertices)
    rank = [1]*len(vertices)
    for source in reversed(order):
        rank[source] = 1+max((rank[target] for target in rows[source]), default=0)
    return dict(width=width, joint=joint, vertices=vertices, rows=rows,
                rank=tuple(rank), bound=max(rank))
