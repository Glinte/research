"""Exact reflection endpoints on certified independent cycle products.

Input component cycles are explicit and fully validated. The modular
algorithm does not discover those cycles or apply to interacting cuts.
"""

from collections import Counter
from math import gcd, lcm, prod

from crossing_duality import catalan, retiming_word
from snaperz import sweep


def merge_residues(residues):
    """Generalized CRT, returning (least residue, modulus) or None."""
    value, modulus = 0, 1
    for target, period in residues:
        common = gcd(modulus, period)
        difference = target - value
        if difference % common:
            return None
        quotient = period // common
        step = 0 if quotient == 1 else (difference // common) * pow(modulus // common, -1, quotient) % quotient
        value += modulus * step
        modulus *= quotient
        value %= modulus
    return value, modulus


class ReflectionProduct:
    """Translation u->u+1 and reflection u_i->c_i-u_i on a finite torus."""

    def __init__(self, periods, shifts):
        self.periods, shifts = tuple(periods), tuple(shifts)
        if (not self.periods or len(self.periods) != len(shifts)
                or any(type(p) is not int or p < 1 for p in self.periods)
                or any(type(c) is not int for c in shifts)):
            raise ValueError('equal nonempty lists of positive periods and integer shifts required')
        self.shifts = tuple(c % p for c, p in zip(shifts, self.periods))
        self.period = lcm(*self.periods)
        self.states = prod(self.periods)
        self.even = tuple(i for i, p in enumerate(self.periods) if p % 2 == 0)
        parities = {self.shifts[i] % 2 for i in self.even}
        self.fixed_phase = None if len(parities) > 1 else -next(iter(parities), 0)
        self.reversible_cycles = (0 if self.fixed_phase is None else
                                  1 << max(0, len(self.even) - 1))
        if self.even:
            valuation = max((self.periods[i] & -self.periods[i]).bit_length() for i in self.even)
            self.maximal_even = tuple(i for i in self.even
                                     if (self.periods[i] & -self.periods[i]).bit_length() == valuation)
            self.anchor = self.maximal_even[0]
        else:
            self.maximal_even, self.anchor = (), None
        self.free_bits = tuple(i for i in self.even if i != self.anchor)

    def _phases(self, phases):
        phases = tuple(phases)
        if len(phases) != len(self.periods) or any(type(t) is not int for t in phases):
            raise ValueError('one integer phase per component required')
        return tuple(t % p for t, p in zip(phases, self.periods))

    def advance(self, phases, elapsed):
        if type(elapsed) is not int:
            raise ValueError('integer elapsed time required')
        return tuple((t + elapsed) % p for t, p in zip(self._phases(phases), self.periods))

    def reflect(self, phases, phase=0):
        if type(phase) is not int:
            raise ValueError('integer reflection phase required')
        return tuple((c + phase - t) % p for c, t, p in zip(self.shifts, self._phases(phases), self.periods))

    def orbit_shift(self, source, target):
        """Least forward time between supplied states, or None if disconnected."""
        source, target = self._phases(source), self._phases(target)
        solution = merge_residues((b - a, p) for a, b, p in zip(source, target, self.periods))
        return None if solution is None else solution[0]

    def census(self):
        total = self.states // self.period
        assert (total - self.reversible_cycles) % 2 == 0
        return dict(states=self.states, period=self.period, cycles=total,
                    reversible_cycles=self.reversible_cycles,
                    exchanged_cycle_pairs=(total - self.reversible_cycles) // 2)

    def _fixed_base(self):
        if self.fixed_phase is None:
            raise ValueError('this product has no reflection-preserved cycles')
        base = []
        for c, p in zip(self.shifts, self.periods):
            rhs = c + self.fixed_phase
            if p % 2 == 0:
                base.append((rhs // 2) % (p // 2))
            else:
                base.append(0 if p == 1 else rhs * pow(2, -1, p) % p)
        return tuple(base)

    def endpoint_pair(self, rank):
        """Rank reversible cycles by endpoint bits, fixing one maximal-2-power bit."""
        if type(rank) is not int or not 0 <= rank < self.reversible_cycles:
            raise ValueError('rank outside the reversible cycle set')
        source = list(self._fixed_base())
        for bit, i in enumerate(self.free_bits):
            source[i] += ((rank >> bit) & 1) * (self.periods[i] // 2)
        source = tuple(source)
        elapsed = self.period // 2 if self.even else (self.period - 1) // 2
        target_phase = self.fixed_phase if self.even else self.fixed_phase - 1
        target = self.advance(source, elapsed)
        assert self.reflect(source, self.fixed_phase) == source
        assert self.reflect(target, target_phase) == target
        return dict(rank=rank, source_phases=source, target_phases=target,
                    source_reflection_phase=self.fixed_phase,
                    target_reflection_phase=target_phase,
                    elapsed=elapsed, primitive_period=self.period)

    def rank_reversible_orbit(self, phases):
        """Identify the reversible cycle of any supplied product state."""
        phases = self._phases(phases)
        base = self._fixed_base()
        equations = []
        for c, u, p in zip(self.shifts, phases, self.periods):
            common = gcd(2, p)
            rhs = c + self.fixed_phase - 2 * u
            if rhs % common:
                raise ValueError('the supplied cycle is exchanged by reflection')
            modulus = p // common
            residue = 0 if modulus == 1 else (rhs // common) * pow(2 // common, -1, modulus) % modulus
            equations.append((residue, modulus))
        solution = merge_residues(equations)
        if solution is None:
            raise ValueError('the supplied cycle is exchanged by reflection')
        endpoint = self.advance(phases, solution[0])
        if self.anchor is not None and endpoint[self.anchor] != base[self.anchor]:
            endpoint = self.advance(endpoint, self.period // 2)
        rank = sum(((endpoint[i] - base[i]) // (self.periods[i] // 2)) << bit
                   for bit, i in enumerate(self.free_bits))
        assert self.endpoint_pair(rank)['source_phases'] == endpoint
        return rank


class SnaperzReflectionProduct:
    """Validate supplied block cycles and realize the arithmetic construction.

    With separators=False, every component except the last must have an
    identically zero terminal coordinate. With separators=True, insert a
    permanent zero between blocks, producing a deficient parked forest.
    """

    def __init__(self, cycles, *, separators=False, work=None):
        if type(separators) is not bool:
            raise ValueError('boolean separator choice required')
        self.work = Counter() if work is None else work
        self.cycles = tuple(tuple(catalan(x) for x in cycle) for cycle in cycles)
        if not self.cycles or any(not cycle for cycle in self.cycles):
            raise ValueError('nonempty component cycles required')
        self.separators = separators
        periods, shifts, mass = [], [], 0
        for i, cycle in enumerate(self.cycles):
            size, width = len(cycle), len(cycle[0])
            if len(set(cycle)) != size or any(len(x) != width for x in cycle):
                raise ValueError('distinct equal-width states required in each cycle')
            for j, x in enumerate(cycle):
                if sweep(x) != cycle[(j + 1) % size]:
                    raise ValueError('component table is not a complete ordinary cycle')
                self.work['component_validation_sweeps'] += 1
                self.work['component_validation_gates'] += width - 1
            if not separators and i < len(self.cycles) - 1 and any(x[-1] for x in cycle):
                raise ValueError('a permanent cut requires a shielded left component or a separator')
            image = retiming_word(cycle[0], self.work)
            try:
                local_phase = cycle.index(image)
            except ValueError as exc:
                raise ValueError('each supplied component cycle must be preserved by D') from exc
            periods.append(size)
            shifts.append(local_phase + mass)
            mass += width
        self.arithmetic = ReflectionProduct(periods, shifts)
        terminal = [x[-1] for x in self.cycles[-1]]
        self.terminal_prefix = [0]
        for bit in terminal:
            self.terminal_prefix.append(self.terminal_prefix[-1] + bit)

    def join(self, phases):
        phases = self.arithmetic._phases(phases)
        result = []
        for i, (cycle, phase) in enumerate(zip(self.cycles, phases)):
            if i and self.separators:
                result.append(0)
            result.extend(cycle[phase])
        return tuple(result)

    def terminal_visits(self, phases, elapsed):
        if type(elapsed) is not int or elapsed < 0:
            raise ValueError('nonnegative elapsed time required')
        start = self.arithmetic._phases(phases)[-1]
        p = self.arithmetic.periods[-1]
        laps, remaining = divmod(elapsed, p)
        end = start + remaining
        answer = laps * self.terminal_prefix[-1]
        answer += self.terminal_prefix[min(end, p)] - self.terminal_prefix[start]
        if end > p:
            answer += self.terminal_prefix[end - p]
        return answer

    def endpoint_pair(self, rank):
        pair = self.arithmetic.endpoint_pair(rank)
        visits = self.terminal_visits(pair['source_phases'], pair['elapsed'])
        return dict(pair, source=self.join(pair['source_phases']),
                    target=self.join(pair['target_phases']),
                    terminal_visits=visits, terminal_parity=visits % 2)
