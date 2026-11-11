"""Polynomial weighted-automaton sums using multiplicities of states.

Only reachable multisets are constructed. The uniform size bound remains
binom(dimension+degree, degree); an operation cap is inconclusive.
"""

from fractions import Fraction
from math import comb

from algebraic_membership import Poly, SynthesisLimit, Work, _allowed_bits


def _increment(multiset, target):
    items = list(multiset)
    for i, (state, count) in enumerate(items):
        if state == target:
            items[i] = (state, count+1)
            return tuple(items)
        if state > target:
            items.insert(i, (target, 1))
            return tuple(items)
    items.append((target, 1))
    return tuple(items)


def _parent(multiset):
    state, count = multiset[0]
    return state, (((state, count-1),)+multiset[1:] if count > 1 else multiset[1:])


class SymmetricTransfer:
    def __init__(self, model, work, max_multisets):
        if type(max_multisets) is not int or max_multisets < 1:
            raise ValueError('positive multiset cap required')
        self.model, self.work, self.max_multisets = model, work, max_multisets
        self.multisets = {()}
        self.rows = {(0, ()): {(): 1}, (1, ()): {(): 1}}
        self.finals = {(): 1}

    def register(self, multiset):
        if multiset not in self.multisets:
            if len(self.multisets) >= self.max_multisets:
                raise SynthesisLimit('symmetric multiset cap; no count certificate produced')
            self.multisets.add(multiset)

    def row(self, bit, multiset):
        pending, cursor = [], multiset
        while (bit, cursor) not in self.rows:
            self.register(cursor)
            pending.append(cursor)
            _, cursor = _parent(cursor)
        for current in reversed(pending):
            source, parent = _parent(current)
            following = {}
            for target_multiset, value in self.rows[bit, parent].items():
                for target, coefficient in self.model.matrices[bit][source].items():
                    self.work.charge()
                    product = value*coefficient
                    if product:
                        after = _increment(target_multiset, target)
                        self.register(after)
                        following[after] = following.get(after, 0)+product
            self.rows[bit, current] = {key: value for key, value in following.items() if value}
        return self.rows[bit, multiset]

    def initial(self, coefficients):
        # Expanding alpha(z)^k supplies the multinomial multiplicities.
        powers, initial = {(): 1}, {}
        for degree, coefficient in enumerate(coefficients):
            if coefficient:
                for multiset, value in powers.items():
                    self.work.charge()
                    product = coefficient*value
                    if product:
                        initial[multiset] = product
            if degree == len(coefficients)-1:
                break
            following = {}
            for multiset, value in powers.items():
                for target, weight in self.model.alpha.items():
                    self.work.charge()
                    product = value*weight
                    if product:
                        after = _increment(multiset, target)
                        self.register(after)
                        following[after] = following.get(after, 0)+product
            powers = {key: value for key, value in following.items() if value}
        return initial

    def final(self, multiset):
        if multiset not in self.finals:
            value = 1
            for state, count in multiset:
                for _ in range(count):
                    self.work.charge()
                    value *= self.model.beta.get(state, 0)
                if not value:
                    break
            self.finals[multiset] = value
        return self.finals[multiset]

    def aggregate(self, width, initial, terminal):
        current = {(0, multiset): value for multiset, value in initial.items()}
        for position in range(2*width):
            self.work.layer(current)
            following = {}
            for (height, multiset), value in current.items():
                for bit, after_height in _allowed_bits(position, height, 2*width, terminal):
                    for after, coefficient in self.row(bit, multiset).items():
                        self.work.charge()
                        product = value*coefficient
                        if product:
                            key = (after_height, after)
                            following[key] = following.get(key, 0)+product
            current = {key: value for key, value in following.items() if value}
        result = 0
        for (height, multiset), value in current.items():
            assert height == 0
            self.work.charge()
            result += value*self.final(multiset)
        return result


def polynomial_sums(width, model, coefficients, max_updates=2000000,
                    max_multisets=50000, max_degree=512):
    """Return sum Q(f(x)) and sum x_last Q(f(x)) over all Catalan x."""
    if type(width) is not int or width < 1 or type(max_updates) is not int or max_updates < 1:
        raise ValueError('positive width and update cap required')
    if type(max_degree) is not int or max_degree < 0:
        raise ValueError('nonnegative degree cap required')
    coefficients = list(coefficients)
    if not coefficients or any(type(v) not in (int, Fraction, Poly) for v in coefficients):
        raise ValueError('nonempty exact coefficient list required')
    while len(coefficients) > 1 and not coefficients[-1]:
        coefficients.pop()
    degree = len(coefficients)-1
    if degree > max_degree:
        raise SynthesisLimit('polynomial degree cap; no count certificate produced')
    work = Work(max_updates)
    transfer = SymmetricTransfer(model, work, max_multisets)
    initial = transfer.initial(coefficients)
    total = transfer.aggregate(width, initial, terminal=False)
    terminal_total = transfer.aggregate(width, initial, terminal=True)
    return {'sum': total, 'terminal_sum': terminal_total,
            'dimension': model.dimension, 'degree': degree,
            'work': {**work.record(), 'constructed_multisets': len(transfer.multisets),
                     'cached_transition_rows': len(transfer.rows),
                     'multiset_cap': max_multisets,
                     'uniform_multiset_bound': comb(model.dimension+degree, degree),
                     'ordered_tensor_states_at_top_degree': model.dimension**degree}}
