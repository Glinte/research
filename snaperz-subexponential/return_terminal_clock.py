"""Terminal-visit cocycle for the certified arithmetic return families.

Includes a bounded experiment with small shielded prefixes inside the
ordinary powers. Construction and physical validation are distinct costs.
No asymptotic improvement is claimed.
"""

from arithmetic_return_family import CANONICAL_FAMILIES, inverse_sweep
from sixteen_section import is_catalan
from snaperz import catalan_number, states, sweep


class WorkLimit(Exception):
    pass


def ledger():
    return dict(literal_sweeps=0, literal_gates=0, inverse_sweeps=0,
                inverse_gates=0, power_queries=0, prefix_lookups=0,
                catalogue_lookups=0, shield_splits=0,
                skipped_prefix_sweeps=0, family_steps=0)


def charge_sweep(work, width, inverse=False):
    if (work.get('sweep_budget') is not None and
            work['literal_sweeps']+work['inverse_sweeps'] >= work['sweep_budget']):
        raise WorkLimit('literal construction/evaluation budget exhausted')
    work['inverse_sweeps' if inverse else 'literal_sweeps'] += 1
    work['inverse_gates' if inverse else 'literal_gates'] += max(0, width-1)


class ShieldPowers:
    """All small Catalan cycles, used only for certified product powers.

    A shielded prefix has an identically zero terminal throughout its
    supplied cycle. Its boundary never interacts, so a power splits.
    The larger suffix still needs evaluation; this is charged explicitly.
    """

    def __init__(self, maximum=8):
        if type(maximum) is not int or not 0 <= maximum <= 8:
            raise ValueError('this bounded experiment supports catalogue widths 0..8')
        self.maximum = maximum
        self.records, self.cycles = {}, []
        self.construction = dict(states=0, sweeps=0, gates=0, cycles=0)
        for width in range(1, maximum+1):
            for initial in states(width):
                if initial in self.records:
                    continue
                orbit, current = [], initial
                while True:
                    orbit.append(current)
                    current = sweep(current)
                    self.construction['sweeps'] += 1
                    self.construction['gates'] += width-1
                    if current == initial:
                        break
                number = len(self.cycles)
                prefix = [0]
                for state in orbit:
                    prefix.append(prefix[-1]+state[-1])
                self.cycles.append((tuple(orbit), tuple(prefix)))
                for phase, state in enumerate(orbit):
                    self.records[state] = number, phase
        self.construction['states'] = len(self.records)
        self.construction['cycles'] = len(self.cycles)

    def known_power(self, state, duration, work):
        work['catalogue_lookups'] += 1
        number, phase = self.records[state]
        orbit, prefix = self.cycles[number]
        period = len(orbit)
        laps, remainder = divmod(duration, period)
        visits = laps*prefix[-1]
        stop = phase+remainder
        if stop <= period:
            visits += prefix[stop]-prefix[phase]
        else:
            visits += prefix[-1]-prefix[phase]+prefix[stop-period]
        return orbit[(phase+duration) % period], visits

    def power(self, state, duration, work):
        state = tuple(state)
        if type(duration) is not int or duration < 0:
            raise ValueError('nonnegative integer duration required')
        work['power_queries'] += 1
        if not state or duration == 0:
            return state, 0
        if state in self.records:
            return self.known_power(state, duration, work)
        mass, selected = 0, 0
        for width in range(1, min(self.maximum, len(state)-1)+1):
            mass += state[width-1]
            if mass != width:
                continue
            work['prefix_lookups'] += 1
            record = self.records.get(state[:width])
            if record is not None and self.cycles[record[0]][1][-1] == 0:
                selected = width
        if selected:
            work['shield_splits'] += 1
            work['skipped_prefix_sweeps'] += duration
            left, zero = self.known_power(state[:selected], duration, work)
            assert zero == 0
            right, visits = self.power(state[selected:], duration, work)
            return left+right, visits
        visits = 0
        for _ in range(duration):
            visits += state[-1]
            charge_sweep(work, len(state))
            state = sweep(state)
        return state, visits


def family_step(state, removed, powers, work):
    """Return endpoint, physical duration, and natural terminal count.

    The input is Catalan with at least two coordinates. A coboundary
    correction is needed on an individual physical section excursion;
    it cancels on a complete family cycle.
    """
    state = tuple(state)
    if (type(removed) is not int or removed not in CANONICAL_FAMILIES or
            len(state) < 2 or not is_catalan(state)):
        raise ValueError('certified family and at least two residual cells required')
    family = CANONICAL_FAMILIES[removed]
    head = state[0]
    current, visits = (0,)+state[1:], 0
    for _ in range(head):
        visits += current[-1]
        charge_sweep(work, len(current))
        current = sweep((current[0]+1,)+current[1:])
    current, extra = powers.power(current, family.q, work)
    visits += extra
    tail, extra = powers.power(current[1:], family.d, work)
    visits += extra
    work['family_steps'] += 1
    return (current[0],)+tail, head+family.constant, visits


def decode_with_potential(state, removed, work):
    """Return D_removed(state) and the exact tail-shift potential."""
    state = tuple(state)
    if (type(removed) is not int or removed not in CANONICAL_FAMILIES or
            len(state) < 2 or not is_catalan(state)):
        raise ValueError('certified family and at least two residual cells required')
    tail, potential = tuple(state[1:]), 0
    for _ in range(removed-1):
        charge_sweep(work, len(tail), inverse=True)
        tail = inverse_sweep(tail)
        potential += tail[-1]
    return (state[0]+removed,)+(0,)*removed+tail, potential


def setup(catalogue_width, max_sweeps):
    if type(max_sweeps) is not int or max_sweeps < 1:
        raise ValueError('positive integer sweep budget required')
    if type(catalogue_width) is not int or not 0 <= catalogue_width <= 8:
        raise ValueError('catalogue width must lie in 0..8')
    catalogue_sweeps = sum(catalan_number(n) for n in range(1, catalogue_width+1))
    if catalogue_sweeps > max_sweeps:
        raise WorkLimit('small catalogue alone exceeds the construction budget')
    powers, work = ShieldPowers(catalogue_width), ledger()
    work['sweep_budget'] = max_sweeps-catalogue_sweeps
    return powers, work


def count(width, removed=16, catalogue_width=8, max_sweeps=1000000):
    """Exact complete pulse count, with no midpoint or decoder replay."""
    if (type(width) is not int or type(removed) is not int or
            removed not in CANONICAL_FAMILIES or width < removed+2):
        raise ValueError('physical width must leave at least two residual cells')
    powers, work = setup(catalogue_width, max_sweeps)
    size = width-removed
    root = current = (size,)+(0,)*(size-1)
    elapsed = visits = 0
    while True:
        current, duration, extra = family_step(current, removed, powers, work)
        elapsed += duration
        visits += extra
        if current == root:
            return dict(width=width, period=elapsed, terminal_visits=visits,
                        epsilon=visits % 2,
                        pulses=(1+visits % 2)*elapsed-width+1,
                        work=work, catalogue_construction=powers.construction,
                        midpoint_replay_sweeps=0)


def first_terminal(initial, removed=16, catalogue_width=8, max_sweeps=1000000):
    """Complete a zero-terminal Catalan input's first-terminal query.

    Find the section literally, then use weighted blocks and their
    corrected visit counts. Replay only the first block containing an
    event. The cap charges all literal forward and inverse evaluations,
    including the fixed small catalogue; skipped physical time is separate.
    """
    initial = tuple(initial)
    if (type(removed) is not int or removed not in CANONICAL_FAMILIES or
            len(initial) < removed+2):
        raise ValueError('physical width must leave at least two residual cells')
    if not is_catalan(initial) or initial[-1] != 0:
        raise ValueError('a zero-terminal Catalan input is required')
    powers, work = setup(catalogue_width, max_sweeps)

    def check_budget():
        if (work['literal_sweeps']+work['inverse_sweeps']+
                powers.construction['sweeps'] > max_sweeps):
            raise WorkLimit('literal construction/evaluation budget exhausted')

    current, elapsed = initial, 0
    while not (current[0] >= removed+1 and not any(current[1:removed+1])):
        charge_sweep(work, len(current))
        current = sweep(current)
        elapsed += 1
        check_budget()
        if current[-1]:
            return dict(first_event=elapsed, endpoint=current, section_entered=False,
                        work=work, catalogue_construction=powers.construction)
    entrance_time, entrance = elapsed, current
    reduced = (current[0]-removed,)+current[removed+1:]
    tail, _ = powers.power(reduced[1:], removed-1, work)
    reduced = (reduced[0],)+tail
    physical, potential = decode_with_potential(reduced, removed, work)
    assert physical == current
    block_records = []
    while True:
        before = dict(work)
        target, duration, natural_visits = family_step(reduced, removed, powers, work)
        decoded, after_potential = decode_with_potential(target, removed, work)
        visits = natural_visits+potential-after_potential
        assert visits >= 0
        check_budget()
        block_records.append(dict(start=elapsed, duration=duration,
                                  natural_visits=natural_visits,
                                  initial_potential=potential, final_potential=after_potential,
                                  physical_visits=visits,
                                  shield_splits=work['shield_splits']-before['shield_splits']))
        if visits or decoded[-1]:
            # Positive-time convention: input at time zero is excluded.
            for offset in range(1, duration+1):
                charge_sweep(work, len(physical))
                physical = sweep(physical)
                check_budget()
                if physical[-1]:
                    return dict(first_event=elapsed+offset, endpoint=physical,
                                section_entered=True, section_entrance=entrance,
                                section_entrance_time=entrance_time,
                                family_blocks=len(block_records), blocks=block_records,
                                final_block_replay_sweeps=offset,
                                work=work, catalogue_construction=powers.construction)
            raise AssertionError('positive visit summary had no positive-time event')
        elapsed += duration
        reduced, physical, potential = target, decoded, after_potential
