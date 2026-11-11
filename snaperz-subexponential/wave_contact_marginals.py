"""Exact contact lattices for complete phase groups of cap-four waves.

Every group contains one wave at each phase. Rank and integer membership
use gcds and residue marginals, without constructing the product orbit.
The common period is known from the proved wave family, not discovered.
"""

from collections import Counter
from math import gcd, lcm

from bounded_four_wave import wave_period, wave_state
from erasure_marginal_clock import natural


def invert_three_filter(values):
    """Solve y[t]+y[t-1]+y[t-2]=values[t] on the zero-sum lattice.

    Explicit O(P) verification helper; not used by the symbolic constructor.
    """
    values = tuple(values)
    period = len(values)
    if (not period or period % 3 == 0 or any(type(v) is not int for v in values)
            or sum(values)):
        raise ValueError('integer zero-sum word of length coprime to three required')
    result, position = [0] * period, 0
    for _ in range(period - 1):
        following = (position + 3) % period
        result[following] = result[position] + values[following] - values[(following - 1) % period]
        position = following
    total = sum(result)
    assert total % period == 0
    offset = total // period
    return tuple(value - offset for value in result)


class CompletePhaseWaves:
    def __init__(self, widths, operation_cap=2_000_000, record_cap=100_000):
        natural(operation_cap, 'operation_cap')
        natural(record_cap, 'record_cap')
        self.operation_cap, self.record_cap = operation_cap, record_cap
        self.work = Counter()
        self.widths = tuple(widths)
        if not self.widths:
            raise ValueError('at least one wave group required')
        self.periods = tuple(wave_period(width) for width in self.widths)
        self.charge('input_groups', len(self.widths))
        self.width = sum(width * period for width, period in zip(self.widths, self.periods))
        self.period = lcm(*self.periods)
        # Inclusion-exclusion for a union of divisor sets, merged by gcd.
        coefficients = {}
        for period in self.periods:
            following = dict(coefficients)
            self.charge('rank_dictionary_copies', len(coefficients))
            following[period] = following.get(period, 0) + 1
            for divisor, coefficient in coefficients.items():
                common = gcd(divisor, period)
                self.charge('rank_gcd_updates')
                following[common] = following.get(common, 0) - coefficient
            self.charge('rank_dictionary_scans', len(following))
            if len(following) > record_cap:
                raise RuntimeError('gcd record cap')
            coefficients = {d: c for d, c in following.items() if c}
            self.work['peak_gcd_records'] = max(self.work['peak_gcd_records'], len(following))
        self.gcd_coefficients = coefficients
        self.rank = sum(divisor * coefficient for divisor, coefficient in coefficients.items())
        self.free_rank = self.width - self.rank

    def charge(self, kind, count=1):
        self.work[kind] += count
        self.work['selected_operations'] += count
        if self.work['selected_operations'] > self.operation_cap:
            raise RuntimeError('wave marginal operation cap')

    def contact_coordinate(self, cut, time=0):
        natural(cut, 'cut', 1)
        if cut > self.width or type(time) is not int:
            raise ValueError('valid cut and integer time required')
        position = cut - 1
        for width, period in zip(self.widths, self.periods):
            self.charge('coordinate_group_checks')
            if position < width * period:
                phase, cell = divmod(position, width)
                return int(cell == width - 1 or
                           (cell == 0 and (time + phase) % period % 3 == 2))
            position -= width * period
        raise AssertionError('unreachable coordinate')

    def reduced_row(self, time=0, coordinate_cap=1_000_000):
        natural(coordinate_cap, 'coordinate_cap')
        if type(time) is not int:
            raise ValueError('integer time required')
        size = sum(self.periods)
        if size > coordinate_cap:
            raise RuntimeError('reduced coordinate cap')
        self.charge('reduced_output_coordinates', size)
        return tuple(tuple(int((time + phase) % period % 3 == 2)
                           for phase in range(period)) for period in self.periods)

    def contains_reduced(self, heads, endpoint):
        """Exact integer membership after interior/endpoint constraints."""
        heads = tuple(heads)
        if type(endpoint) is not int or len(heads) != len(self.periods):
            raise ValueError('one head array per group and an integer endpoint required')
        for word, period in zip(heads, self.periods):
            self.charge('membership_input_coordinates', len(word))
            if len(word) != period or any(type(value) is not int for value in word):
                raise ValueError('integer head arrays of the specified periods required')
            if sum(word) != ((period - 1) // 3) * endpoint:
                return False
        for i, period in enumerate(self.periods):
            for j in range(i):
                other = self.periods[j]
                common = gcd(period, other)
                self.charge('membership_gcds')
                first, second = [0] * common, [0] * common
                self.charge('marginal_coordinates', period + other)
                for residue, value in enumerate(heads[i]):
                    first[residue % common] += value
                for residue, value in enumerate(heads[j]):
                    second[residue % common] += value
                offset = (period - other) // (3 * common) * endpoint
                assert (period - other) % (3 * common) == 0
                self.charge('marginal_comparisons', common)
                if any(a - b != offset for a, b in zip(first, second)):
                    return False
        return True

    def contains(self, vector):
        """Membership in the full physical contact lattice, including zeros."""
        if len(vector) != self.width:
            raise ValueError('one integer per physical cut required')
        self.charge('ambient_input_coordinates', self.width)
        if any(type(value) is not int for value in vector):
            raise ValueError('integer coordinates required')
        endpoint, offset, heads = vector[self.widths[0] - 1], 0, []
        for width, period in zip(self.widths, self.periods):
            group = []
            for _ in range(period):
                group.append(vector[offset])
                if vector[offset + width - 1] != endpoint or any(vector[offset + 1:offset + width - 1]):
                    return False
                offset += width
            heads.append(group)
        return self.contains_reduced(heads, endpoint)

    def state_at(self, time=0, coordinate_cap=1_000_000):
        natural(coordinate_cap, 'coordinate_cap')
        if type(time) is not int:
            raise ValueError('integer time required')
        if self.width > coordinate_cap:
            raise RuntimeError('physical coordinate cap')
        self.charge('physical_output_coordinates', self.width)
        return tuple(value for width, period in zip(self.widths, self.periods)
                     for phase in range(period) for value in wave_state(width, time + phase))
