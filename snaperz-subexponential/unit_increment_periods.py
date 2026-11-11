"""Finite audit tools for recurrent maps with unit increments.

These routines inspect explicit small boxes and supplied periods. They
are not a succinct-map verifier or a canonical period constructor.
"""

from itertools import product
from math import lcm


def prime_powers(value, work=None):
    if type(value) is not int or value < 1:
        raise ValueError('a positive integer period is required')
    if work is None:
        work = {}
    remaining, divisor, result = value, 2, []
    while divisor*divisor <= remaining:
        power, exponent = 1, 0
        while True:
            work['trial_divisions'] = work.get('trial_divisions', 0)+1
            if remaining % divisor:
                break
            remaining //= divisor
            power *= divisor
            exponent += 1
        if exponent:
            result.append((divisor, exponent, power))
        divisor += 1
    if remaining > 1:
        result.append((remaining, 1, remaining))
    return tuple(result)


def necessary_dimension(period, work=None):
    """Smallest k for which period divides lcm(1,...,k), not sufficiency."""
    return max((power for _, _, power in prime_powers(period, work)), default=1)


def box_states(bounds):
    bounds = tuple(bounds)
    if not bounds or any(type(a) is not int or a < 0 for a in bounds):
        raise ValueError('nonnegative integer bounds in positive dimension required')
    return tuple(sorted(product(*(range(a+1) for a in bounds)), key=lambda x: (sum(x), x)))


def unit_increment_violation(bounds, mapping, work=None):
    if work is None:
        work = {}
    states = box_states(bounds)
    domain = set(states)
    if set(mapping) != domain or any(value not in domain for value in mapping.values()):
        raise ValueError('a complete map from the supplied box to itself is required')
    for state in states:
        for i, value in enumerate(state):
            if value == bounds[i]:
                continue
            neighbour = state[:i]+(value+1,)+state[i+1:]
            difference = tuple(b-a for a, b in zip(mapping[state], mapping[neighbour]))
            work['unit_edges'] = work.get('unit_edges', 0)+1
            if any(a < 0 for a in difference) or sum(difference) > 1:
                return dict(source=state, neighbour=neighbour, difference=difference)
    return None


def cycles(mapping):
    finished, result = set(), []
    for root in mapping:
        if root in finished:
            continue
        positions, path, current = {}, [], root
        while current not in positions and current not in finished:
            positions[current] = len(path)
            path.append(current)
            current = mapping[current]
        if current in positions:
            result.append(tuple(path[positions[current]:]))
        finished.update(path)
    return tuple(result)


def lattice_certificate(bounds, mapping, work=None):
    """Check the proof structure on a complete, explicitly supplied map."""
    if work is None:
        work = {}
    violation = unit_increment_violation(bounds, mapping, work)
    if violation is not None:
        raise ValueError('the supplied map violates unit increments')
    orbit_list = cycles(mapping)
    recurrent = {x for orbit in orbit_list for x in orbit}
    bottom = tuple(map(min, zip(*recurrent)))
    assert bottom in recurrent
    for left in recurrent:
        for right in recurrent:
            meet = tuple(map(min, left, right))
            join = tuple(map(max, left, right))
            assert meet in recurrent and join in recurrent
            assert mapping[meet] == tuple(map(min, mapping[left], mapping[right]))
            assert mapping[join] == tuple(map(max, mapping[left], mapping[right]))
            work['lattice_pairs'] = work.get('lattice_pairs', 0)+1
    irreducibles, pivot = set(), {}
    for state in recurrent-{bottom}:
        lower = [x for x in recurrent if x != state and all(a <= b for a, b in zip(x, state))]
        predecessor = tuple(map(max, zip(*lower)))
        if predecessor != state:
            irreducibles.add(state)
            pivot[state] = next(i for i, (a, b) in enumerate(zip(predecessor, state)) if a < b)
    assert {mapping[x] for x in irreducibles} == irreducibles
    irreducible_cycles = cycles({x: mapping[x] for x in irreducibles})
    for orbit in irreducible_cycles:
        assert len({pivot[x] for x in orbit}) == len(orbit) <= len(bounds)
    universal_period = lcm(*range(1, len(bounds)+1))
    permutation_order = lcm(*(len(orbit) for orbit in irreducible_cycles))
    assert universal_period % permutation_order == 0
    assert all(permutation_order % len(orbit) == 0 for orbit in orbit_list)
    return dict(dimension=len(bounds), bounds=tuple(bounds),
                recurrent_states=len(recurrent), periods=sorted({len(c) for c in orbit_list}),
                join_irreducibles=len(irreducibles),
                irreducible_periods=sorted(len(c) for c in irreducible_cycles),
                lattice_action_order=permutation_order, lcm_bound=universal_period)


def small_unit_maps(bounds, work=None, max_maps=100000):
    """Exhaustive topological enumeration, with an explicit output cap."""
    states = box_states(bounds)
    if type(max_maps) is not int or max_maps < 1:
        raise ValueError('a positive map enumeration cap is required')
    if work is None:
        work = {}
    mapping, yielded = {}, 0

    def upper_neighbours(value):
        yield value
        for i, a in enumerate(value):
            if a < bounds[i]:
                yield value[:i]+(a+1,)+value[i+1:]

    def visit(position):
        nonlocal yielded
        if position == len(states):
            if yielded == max_maps:
                raise RuntimeError('explicit map enumeration cap exhausted')
            yielded += 1
            work['maps'] = work.get('maps', 0)+1
            yield dict(mapping)
            return
        state = states[position]
        predecessors = [state[:i]+(a-1,)+state[i+1:] for i, a in enumerate(state) if a]
        candidates = (set(states) if not predecessors else
                      set(upper_neighbours(mapping[predecessors[0]])))
        for previous in predecessors[1:]:
            candidates.intersection_update(upper_neighbours(mapping[previous]))
        for value in sorted(candidates):
            mapping[state] = value
            work['partial_assignments'] = work.get('partial_assignments', 0)+1
            yield from visit(position+1)

    yield from visit(0)
