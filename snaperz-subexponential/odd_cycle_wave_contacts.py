"""Cap-four wave products with one contact Z/2 factor per odd cycle.

Axes are pairwise coprime integers congruent to two modulo three. For
each graph edge retain precisely the residue cells whose two values
are both zero or both positive. No product orbit is constructed.
"""

from collections import Counter
from dataclasses import dataclass
from math import gcd, prod

from bounded_four_wave import wave_state
from erasure_marginal_clock import natural


@dataclass(frozen=True)
class Edge:
    first: int
    second: int
    inverse: int

    @property
    def period(self):
        return self.first * self.second

    @property
    def width(self):
        return (self.period + 8) // 3

    @property
    def heads(self):
        return 1 + (self.first - 1) * (self.second - 1)

    def cell(self, index):
        if index == 0:
            return 0, 0
        a, b = divmod(index - 1, self.second - 1)
        return a + 1, b + 1

    def phase(self, index):
        a, b = self.cell(index)
        residue = a + self.first * ((b - a) * self.inverse % self.second)
        return self.period - 1 - residue


class OddCycleWaveContacts:
    def __init__(self, cycles, operation_cap=2_000_000, record_cap=100_000):
        natural(operation_cap, 'operation_cap')
        natural(record_cap, 'record_cap')
        self.operation_cap = operation_cap
        self.work = Counter()
        self.cycles = tuple(tuple(cycle) for cycle in cycles)
        if not self.cycles or any(len(cycle) < 3 or len(cycle) % 2 == 0 for cycle in self.cycles):
            raise ValueError('nonempty collection of odd cycles of length at least three required')
        self.axes = tuple(axis for cycle in self.cycles for axis in cycle)
        if any(type(axis) is not int or axis < 2 or axis % 3 != 2 for axis in self.axes):
            raise ValueError('integer axes at least two, congruent to two modulo three required')
        self.charge('input_axes', len(self.axes))
        # Axis entries in cycles and the flat list, CRT weights and edges;
        # three group descriptors per cycle. Output arrays have separate caps.
        self.record_references = 4 * len(self.axes) + 3 * len(self.cycles)
        if self.record_references > record_cap:
            raise RuntimeError('odd-cycle record cap')
        for i, axis in enumerate(self.axes):
            for other in self.axes[:i]:
                self.charge('coprimality_gcds')
                if gcd(axis, other) != 1:
                    raise ValueError('all axes must be pairwise coprime, including across groups')
        self.period = prod(self.axes)
        self.charge('period_products', len(self.axes))
        self.crt_weights = tuple((self.period // axis) * pow(self.period // axis, -1, axis)
                                 for axis in self.axes)
        self.charge('crt_weight_constructions', len(self.axes))
        self.groups = tuple(tuple(Edge(a, b, pow(a, -1, b))
                                  for a, b in zip(cycle, cycle[1:] + cycle[:1]))
                            for cycle in self.cycles)
        self.charge('edge_constructions', len(self.axes))
        self.head_counts = tuple(sum(edge.heads for edge in group) for group in self.groups)
        self.width = sum(edge.heads * edge.width for group in self.groups for edge in group)
        self.rank = 1 + sum(self.head_counts)
        self.free_rank = self.width - self.rank
        self.torsion_rank = len(self.cycles)
        self.torsion_order = 1 << self.torsion_rank
        self.charge('metadata_edges', len(self.axes))

    def charge(self, kind, count=1):
        self.work[kind] += count
        self.work['selected_operations'] += count
        if self.work['selected_operations'] > self.operation_cap:
            raise RuntimeError('odd-cycle operation cap')

    def reduced_row(self, time=0, coordinate_cap=1_000_000):
        natural(coordinate_cap, 'coordinate_cap')
        if type(time) is not int:
            raise ValueError('integer time required')
        size = sum(self.head_counts)
        if size > coordinate_cap:
            raise RuntimeError('reduced coordinate cap')
        self.charge('head_phase_constructions', size)
        self.charge('reduced_output_coordinates', size)
        return tuple(tuple(int((time + edge.phase(j)) % edge.period % 3 == 2)
                           for edge in group for j in range(edge.heads)) for group in self.groups)

    def contains_reduced(self, heads, endpoint):
        heads = tuple(heads)
        if type(endpoint) is not int or len(heads) != len(self.groups):
            raise ValueError('one head array per cycle and an integer endpoint required')
        for word, size in zip(heads, self.head_counts):
            self.charge('membership_coordinates', len(word))
            if len(word) != size or any(type(value) is not int for value in word):
                raise ValueError('integer head arrays of the specified sizes required')
            if sum(word) % 2:
                return False
        return True

    def contains_sparse(self, entries, endpoint=0):
        """Unlisted heads are zero; repeated (group,index) entries add."""
        if type(endpoint) is not int:
            raise ValueError('integer endpoint required')
        parity = [0] * len(self.groups)
        self.charge('sparse_group_coordinates', len(parity))
        for group, index, value in entries:
            self.charge('sparse_membership_entries')
            self.check_head(group, index)
            if type(value) is not int:
                raise ValueError('integer head coefficient required')
            parity[group] ^= value % 2
        return not any(parity)

    def contact_coordinate(self, cut, time=0):
        natural(cut, 'cut', 1)
        if cut > self.width or type(time) is not int:
            raise ValueError('valid cut and integer time required')
        position = cut - 1
        for group in self.groups:
            for edge in group:
                self.charge('coordinate_edge_checks')
                extent = edge.heads * edge.width
                if position < extent:
                    index, cell = divmod(position, edge.width)
                    if cell == edge.width - 1:
                        return 1
                    if cell:
                        return 0
                    self.charge('head_phase_constructions')
                    return int((time + edge.phase(index)) % edge.period % 3 == 2)
                position -= extent
        raise AssertionError('unreachable coordinate')

    def state_at(self, time=0, coordinate_cap=1_000_000):
        natural(coordinate_cap, 'coordinate_cap')
        if type(time) is not int:
            raise ValueError('integer time required')
        if self.width > coordinate_cap:
            raise RuntimeError('physical coordinate cap')
        self.charge('head_phase_constructions', sum(self.head_counts))
        self.charge('physical_output_coordinates', self.width)
        return tuple(value for group in self.groups for edge in group for j in range(edge.heads)
                     for value in wave_state(edge.width, time + edge.phase(j)))

    def contains(self, vector):
        if len(vector) != self.width:
            raise ValueError('one integer per physical cut required')
        self.charge('ambient_input_coordinates', len(vector))
        if any(type(value) is not int for value in vector):
            raise ValueError('integer coordinates required')
        endpoint = vector[self.groups[0][0].width - 1]
        offset = 0
        for group in self.groups:
            total = 0
            for edge in group:
                for _ in range(edge.heads):
                    total += vector[offset]
                    if (vector[offset + edge.width - 1] != endpoint
                            or any(vector[offset + 1:offset + edge.width - 1])):
                        return False
                    offset += edge.width
            if total % 2:
                return False
        return True

    def check_head(self, group, index):
        if (type(group) is not int or type(index) is not int
                or not 0 <= group < len(self.groups) or not 0 <= index < self.head_counts[group]):
            raise ValueError('valid group and head index required')

    def crt_time(self, group, values):
        offset = sum(len(cycle) for cycle in self.cycles[:group])
        self.charge('witness_crt_terms', len(values))
        # All other groups have residue zero at their axes.
        return sum(value * weight for value, weight in
                   zip(values, self.crt_weights[offset:offset + len(values)])) % self.period

    def singleton_time(self, group, edge_index, first, second):
        length = len(self.cycles[group])
        values = [0] * length
        values[edge_index] = first
        values[(edge_index + 1) % length] = second
        for offset in range(2, length):
            values[(edge_index + offset) % length] = int(bool(second) != bool((offset - 1) % 2))
        self.charge('witness_assignment_coordinates', length)
        return self.crt_time(group, values)

    def torsion_witness(self, group, index):
        """At most 15 physical contact rows combine to twice the chosen head.

        Coefficient sum is zero, so all endpoint coordinates cancel.
        This is a sparse all-width certificate, not a product-period scan.
        """
        self.check_head(group, index)
        remaining = index
        for edge_index, edge in enumerate(self.groups[group]):
            self.charge('witness_edge_checks')
            if remaining < edge.heads:
                first, second = edge.cell(remaining)
                break
            remaining -= edge.heads
        length = len(self.cycles[group])
        three = (0, 0, 0) + tuple(j % 2 for j in range(3, length))
        self.charge('witness_assignment_coordinates', length)
        mu = Counter({self.crt_time(group, three): 1})
        for position in (0, 1, length - 1):
            mu[self.singleton_time(group, position, 0, 0)] -= 1
        mu[self.singleton_time(group, edge_index, first, second)] += 2
        coefficients = Counter()
        for time, value in mu.items():
            for shift in range(3):
                self.charge('witness_filter_terms')
                coefficients[(time + shift) % self.period] -= value
        result = {time: value for time, value in sorted(coefficients.items()) if value}
        assert sum(result.values()) == 0 and len(result) <= 15
        return result
