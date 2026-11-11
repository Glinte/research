"""Finite prefix certificates for erodible cycles with a persistent cap.

No temporal period bound is assumed. The contact condition is necessary
at each prefix; the closed terminal test is exact. See capped-erodible-four.md.
"""

from dataclasses import dataclass
from functools import lru_cache
from sector_four_certificate import cyclic_components
from snaperz import sweep


@dataclass(frozen=True)
class PrefixCertificate:
    cap: int
    width: int
    vertices: tuple
    rows: tuple
    components: tuple
    retained: frozenset


def contact_mask(word):
    height, mask = 0, 0
    for j, value in enumerate(word):
        height += value-1
        if height == 0:
            mask |= 1 << j
    return mask


def extend_prefixes(previous, cap, *, max_vertices=200000, work=None):
    """Construct the next complete overapproximation, or raise on budget."""
    if type(cap) is not int or cap < 1:
        raise ValueError('a positive integer occupancy cap is required')
    if type(max_vertices) is not int or max_vertices < 1:
        raise ValueError('a positive vertex cap is required')
    previous = frozenset(previous)
    if not previous:
        raise ValueError('empty prefixes already certify extinction')
    old_width = len(next(iter(previous)))
    if any(len(x) != old_width or any(type(a) is not int or not 0 <= a <= cap for a in x)
           or any(sum(x[:j]) < j for j in range(1, old_width+1)) for x in previous):
        raise ValueError('valid equal-width capped prefixes are required')
    if work is None:
        work = {}
    width = old_width+1
    vertices = []
    for x in sorted(previous):
        for a in range(max(0, width-sum(x)), cap+1):
            if len(vertices) == max_vertices:
                raise RuntimeError('prefix vertex budget exhausted')
            vertices.append(x+(a,))
    vertices = tuple(vertices)
    lookup = {x: i for i, x in enumerate(vertices)}
    rows = []
    for x in vertices:
        targets = set()
        for b in range(cap+1):
            y = sweep(x+(b,))[:-1]
            work['extension_sweeps'] = work.get('extension_sweeps', 0)+1
            work['extension_gates'] = work.get('extension_gates', 0)+width
            if y in lookup:
                targets.add(lookup[y])
        rows.append(tuple(sorted(targets)))
    rows = tuple(rows)
    recurrent = cyclic_components(rows)
    covered = {i for component in recurrent for i in component}
    components = tuple(sorted(recurrent+tuple((i,) for i in range(len(vertices)) if i not in covered)))
    retained = set()
    for component in recurrent:
        mask = 0
        for i in component:
            mask |= contact_mask(vertices[i])
        if mask == (1 << width)-1:
            retained.update(vertices[i] for i in component)
    return PrefixCertificate(cap, width, vertices, rows, components, frozenset(retained))


def terminal_cycles(prefixes, work=None):
    """All actual erodible capped cycles in a complete prefix superset."""
    if work is None:
        work = {}
    domain = {x for x in prefixes if sum(x) == len(x)}
    seen, result = set(), []
    for root in sorted(domain):
        if root in seen:
            continue
        positions, path, x = {}, [], root
        while x in domain and x not in seen and x not in positions:
            positions[x] = len(path)
            path.append(x)
            x = sweep(x)
            work['terminal_sweeps'] = work.get('terminal_sweeps', 0)+1
            work['terminal_gates'] = work.get('terminal_gates', 0)+len(x)-1
        if x in positions:
            orbit = tuple(path[positions[x]:])
            mask = 0
            for y in orbit:
                mask |= contact_mask(y)
            if mask == (1 << len(root))-1:
                first = orbit.index(min(orbit))
                result.append(orbit[first:]+orbit[:first])
        seen.update(path)
    return tuple(sorted(result))


@lru_cache(maxsize=1)
def _catalogue_index():
    from capped_erodible_catalogue import CYCLES
    index = {(): (((),), 0, 0)}
    for width, period, root, visits in CYCLES:
        x, orbit = root, []
        for _ in range(period):
            assert len(x) == width and x not in orbit
            orbit.append(x)
            x = sweep(x)
        assert x == root and sum(x[-1] for x in orbit) == visits
        orbit = tuple(orbit)
        for phase, x in enumerate(orbit):
            assert x not in index
            index[x] = (orbit, phase, visits)
    return index


def advance_capped_erodible(state, duration):
    """Exact long-time query, or None outside the erodible cap-four class.

    The fixed complete catalogue costs 715 short sweeps to initialize
    once. Thereafter no source sweeps are needed. The empty state is
    supported separately. Invalid Catalan input is an error.
    """
    if type(duration) is not int or duration < 0:
        raise ValueError('a nonnegative integer duration is required')
    state, height = tuple(state), 0
    for value in state:
        if type(value) is not int or value < 0:
            raise ValueError('a Catalan state is required')
        height += value-1
        if height < 0:
            raise ValueError('a Catalan state is required')
    if height:
        raise ValueError('a Catalan state is required')
    if len(state) > 20:
        return None
    entry = _catalogue_index().get(state)
    if entry is None:
        return None
    orbit, phase, visits = entry
    period = len(orbit)
    laps, remainder = divmod(duration, period)
    count = laps*visits+sum(orbit[(phase+t) % period][-1]
                            for t in range(remainder))
    return dict(endpoint=orbit[(phase+duration) % period], elapsed=duration,
                terminal_visits=count, terminal_parity=count % 2, primitive_period=period)
