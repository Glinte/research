"""One-sided projection filters and exact finite cascade diagnostics.

Allowed values are learned from a supplied complete positive set. This
module does not supply a cheap constructor for that set. Randomized-rate
formulas concern the specified finite population, not unseen inputs.
"""

from collections import Counter
from fractions import Fraction
from itertools import combinations
from math import comb


def projection_filters(positives, arity):
    positives = list(positives)
    if not positives or not 1 <= arity <= len(positives[0]):
        raise ValueError('nonempty positive set and valid arity required')
    n = len(positives[0])
    if any(len(x) != n for x in positives):
        raise ValueError('mixed state widths')
    return [(coords, {tuple(x[i] for i in coords) for x in positives})
            for coords in combinations(range(n), arity)]


def passes(state, filters):
    return all(tuple(state[i] for i in coords) in allowed for coords, allowed in filters)


def coverage(negatives, filters):
    """Rejection counts per point and exact filter masks on this population."""
    negatives = list(negatives)
    rejected = [0]*len(negatives)
    masks = []
    for coords, allowed in filters:
        bits = bytearray((len(negatives)+7)//8)
        for j, x in enumerate(negatives):
            if tuple(x[i] for i in coords) not in allowed:
                rejected[j] += 1
                bits[j//8] |= 1 << (j % 8)
        masks.append(int.from_bytes(bits, 'little'))
    return {'histogram': dict(sorted(Counter(rejected).items())), 'rejection_masks': masks,
            'negative_points': len(negatives), 'filters': len(filters),
            'tuple_tests': len(negatives)*len(filters)}


def expected_survivors(histogram, filter_count, draws, replacement=True):
    """Exact expectation over uniformly chosen filters, including correlations."""
    if filter_count < 1 or draws < 0 or (not replacement and draws > filter_count):
        raise ValueError('invalid filter count or number of draws')
    total = Fraction(0)
    for rejected, count in histogram.items():
        if not 0 <= rejected <= filter_count or count < 0:
            raise ValueError('invalid rejection histogram')
        if replacement:
            probability = Fraction(filter_count-rejected, filter_count)**draws
        else:
            probability = Fraction(comb(filter_count-rejected, draws), comb(filter_count, draws))
        total += count*probability
    return total


def cascade_trace(rejection_masks, negative_points, order):
    """Actual survivor counts and the invalid marginal-product prediction."""
    if sorted(order) != list(range(len(rejection_masks))) or negative_points < 1:
        raise ValueError('a permutation of the filters and nonempty population required')
    live = (1 << negative_points)-1
    naive = Fraction(1)
    trace = []
    for stage, index in enumerate(order, 1):
        before = live.bit_count()
        live &= ~rejection_masks[index]
        after = live.bit_count()
        marginal = Fraction(negative_points-rejection_masks[index].bit_count(), negative_points)
        naive *= marginal
        if stage & (stage-1) == 0 or stage == len(order):
            trace.append({'stage': stage, 'survivors': after,
                          'conditional_pass_fraction': str(Fraction(after, before)) if before else None,
                          'naive_expected_survivors': str(negative_points*naive)})
    return trace


def whitelist_false_positive(positive_keys, buckets):
    """Uniform independent hashing of distinct positive keys and one new key."""
    if type(positive_keys) is not int or positive_keys < 1 or type(buckets) is not int or buckets < 1:
        raise ValueError('positive integer key and bucket counts required')
    return 1-Fraction(buckets-1, buckets)**positive_keys


def enumerate_pair_hull(positives, node_cap=200000, witness_cap=32):
    """Bounded exact CSP search; a cap gives only a lower bound on its size."""
    positives = list(positives)
    positive_set = set(positives)
    n = len(positives[0])
    values = [sorted({x[i] for x in positives}) for i in range(n)]
    allowed = {(i, j): {(x[i], x[j]) for x in positives} for i, j in combinations(range(n), 2)}
    nodes, accepted, true_members, limited = 0, 0, 0, False
    witnesses = []

    def visit(prefix, mass):
        nonlocal nodes, accepted, true_members, limited
        nodes += 1
        if nodes > node_cap:
            limited = True
            return
        i = len(prefix)
        if i == n:
            if mass == n:
                x = tuple(prefix)
                accepted += 1
                true_members += x in positive_set
                if x not in positive_set and len(witnesses) < witness_cap:
                    witnesses.append(x)
            return
        for value in values[i]:
            if not i+1 <= mass+value <= n:
                continue
            if all((previous, value) in allowed[j, i] for j, previous in enumerate(prefix)):
                visit(prefix+[value], mass+value)
                if limited:
                    return

    visit([], 0)
    return {'status': 'node_cap' if limited else 'complete', 'nodes': nodes,
            'accepted_states_seen': accepted, 'canonical_states_seen': true_members,
            'false_positive_states_seen': accepted-true_members, 'witnesses': witnesses}
