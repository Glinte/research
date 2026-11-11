"""Finite controls for the generic powered-oracle counting limitation.

The conjugacy uses O(n) source queries and polynomial Catalan ranking.
It constructs a family of oracle permutations, not the Snaperz sweep.
Asymptotic query lower bounds come from the proof, not these controls.
"""

from fractions import Fraction

from arithmetic_return_family import inverse_sweep
from interval_order import rank, unrank
from snaperz import catalan_number, sweep


def extend_partial_permutation(inputs, outputs):
    inputs, outputs = tuple(inputs), tuple(outputs)
    if len(inputs) != len(outputs) or len(set(inputs)) != len(inputs) or len(set(outputs)) != len(outputs):
        raise ValueError('an injective partial permutation is required')
    universe = set(inputs) | set(outputs)
    mapping = dict(zip(inputs, outputs))
    mapping.update(zip(sorted(universe - set(inputs)), sorted(universe - set(outputs))))
    inverse = {value: key for key, value in mapping.items()}
    assert set(mapping) == set(inverse) == universe
    return mapping, inverse


def membership_coupling_bound(size, queries, small_cycle_bound, known_chain=1):
    """Conservative disagreement bound, including a root in the small cycle.

    Assumes the exchangeable two-cycle distribution from the proof. It is
    not a bound for an arbitrary fixed permutation or a concrete algorithm.
    """
    if (any(type(v) is not int for v in (size, queries, small_cycle_bound, known_chain))
            or size < 1 or queries < 0 or not 0 <= small_cycle_bound < size
            or not 1 <= known_chain <= size):
        raise ValueError('valid finite distribution parameters required')
    remaining = size - known_chain - 2 * queries
    if remaining <= 0:
        return Fraction(1)
    return min(Fraction(1), Fraction(small_cycle_bound, size)
               + Fraction(queries * small_cycle_bound, remaining))


def catalan_parameters(width, exponent_bits):
    if type(width) is not int or not 4 <= width <= 128:
        raise ValueError('audit width between four and 128 required')
    total = catalan_number(width)
    bits = 3 * ((total.bit_length() - 1) // 3)
    if type(exponent_bits) is not int or exponent_bits < bits:
        raise ValueError('exponent bit bound must cover source labels')
    size = 1 << bits
    return dict(width=width, catalan_states=total, source_label_bits=bits,
                source_states=size, small_cycle_bound=1 << (2 * bits // 3),
                root_cone_states=2 * width - 3, exponent_bits=exponent_bits,
                asymptotic_scale_squared=Fraction(1 << (2 * bits // 3), exponent_bits),
                scope='scale for an asymptotic Omega theorem, not a finite numerical query lower bound')


class ConedCatalanOracle:
    """Relabel a source permutation while exposing the actual short root cone.

    source_power(k,y) returns pi^k(y); source_member(y) recognizes the
    source_root cycle. The source root must have period at least 2n-3.
    The constructor detects a violation of this promise by its sampled chain.
    Padding states are fixed points outside the distinguished cycle.
    """

    def __init__(self, width, label_bits, source_power, source_member, source_root=0):
        if (type(width) is not int or not 4 <= width <= 128
                or type(label_bits) is not int or not 1 <= label_bits <= 2 * width):
            raise ValueError('valid width and source label bits required')
        self.width, self.size = width, 1 << label_bits
        self.half_cone = width - 2
        count = 2 * self.half_cone + 1
        if not count <= self.size <= catalan_number(width):
            raise ValueError('source universe must contain the cone and fit the Catalan domain')
        if type(source_root) is not int or not 0 <= source_root < self.size:
            raise ValueError('source root is outside its universe')
        self.source_power, self.source_member = source_power, source_member
        self.work = dict(constructor_power_queries=0, query_power_calls=0, query_member_calls=0,
                         cone_forward_sweeps=self.half_cone, cone_inverse_sweeps=self.half_cone,
                         cone_local_gates=2 * self.half_cone * (width - 1))
        root = (width,) + (0,) * (width - 1)
        backward, forward = [root], [root]
        for _ in range(self.half_cone):
            backward.append(inverse_sweep(backward[-1]))
            forward.append(sweep(forward[-1]))
        self.cone = tuple(reversed(backward[1:])) + tuple(forward)
        assert len(set(self.cone)) == count
        self.root = root
        self.rank_names, self.inverse_rank_names = extend_partial_permutation(
            range(count), (rank(state) for state in self.cone))
        chain = [source_root]
        for exponent in range(1, count):
            value = source_power(exponent, source_root)
            self.work['constructor_power_queries'] += 1
            if type(value) is not int or not 0 <= value < self.size:
                raise ValueError('invalid source power response')
            chain.append(value)
        if len(set(chain)) != count:
            raise ValueError('source root period is too short for the promised cone')
        self.source_names, self.inverse_source_names = extend_partial_permutation(chain, range(count))

    def state_from_source(self, label):
        if type(label) is not int or not 0 <= label < self.size:
            raise ValueError('source label out of range')
        slot = self.source_names.get(label, label)
        return unrank(self.width, self.rank_names.get(slot, slot))

    def source_from_state(self, state):
        if len(state) != self.width:
            raise ValueError('wrong Catalan width')
        value = rank(state)
        slot = self.inverse_rank_names.get(value, value)
        return None if slot >= self.size else self.inverse_source_names.get(slot, slot)

    def power(self, exponent, state):
        if type(exponent) is not int or exponent < 0:
            raise ValueError('nonnegative binary exponent required')
        source = self.source_from_state(state)
        if source is None:
            return tuple(state)
        self.work['query_power_calls'] += 1
        return self.state_from_source(self.source_power(exponent, source))

    def member(self, state):
        source = self.source_from_state(state)
        if source is None:
            return False
        self.work['query_member_calls'] += 1
        return bool(self.source_member(source))
