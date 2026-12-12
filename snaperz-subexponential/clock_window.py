"""Exact least-squares clock error and Boolean rigidity on the first shared arc."""

from collections import Counter
from fractions import Fraction
from itertools import accumulate, combinations

from pair_marginal_obstruction import HORIZON, initial_history

TRADES = (
    ((47, 71, 177, 203, 235, 301), (35, 99, 103, 145, 169, 247)),
    ((99, 103, 169, 335), (71, 165, 203, 235)),
    ((71, 203, 271, 337), (101, 103, 169, 201)),
    ((71, 203, 267, 365), (103, 169, 233, 333)),
    ((108, 140, 174, 374), (244, 276, 310, 342)),
    ((71, 177, 203, 379), (103, 169, 247, 347)),
)


def window():
    data = initial_history(16)
    assert len(set(data)) == HORIZON+1 and not any(x[-1] for x in data[1:])
    assert all(x[0] != 16 for x in data[:-1])
    return data


def _zones(data, t):
    x = data[t]
    j = 10+t % 2
    return (x[:8], x[8:j], x[j:])


def check_trade(data, plus, minus):
    assert len({t % 2 for t in plus+minus}) == 1
    assert len(set(plus+minus)) == len(plus+minus)
    assert len({tuple(map(sum, _zones(data, t))) for t in plus+minus}) == 1
    for i, j in combinations(range(3), 2):
        def counts(times, i=i, j=j):
            return Counter((_zones(data, t)[i], _zones(data, t)[j]) for t in times)
        assert counts(plus) == counts(minus)


def _events(data, augmented):
    bins = {}
    for t, row in enumerate(data):
        if augmented:
            row = tuple(zip(row, accumulate(row, initial=0)))
        for i, j in combinations(range(len(row)), 2):
            key = i, j, row[i], row[j]
            bins[key] = bins.get(key, 0) | 1 << t
    return set(bins.values())


def _echelon(vectors):
    basis = {}
    for v in vectors:
        while v:
            i = v.bit_length()-1
            if i not in basis:
                basis[i] = v
                break
            v ^= basis[i]
    return basis


def _solve(augmented):
    rows = [[Fraction(x) for x in row] for row in augmented]
    for i, row in enumerate(rows):
        if not row[i]:
            raise ArithmeticError("singular Gram matrix")
        pivot = [x/row[i] for x in row]
        rows[i] = pivot
        for j, other in enumerate(rows):
            if i != j:
                rows[j] = [a-b*other[i] for a, b in zip(other, pivot)]
    return [v[-1] for v in rows]


def best_clock():
    """Exact minimum on all 435 increments, measured against constant one."""
    data = window()
    vectors = []
    for plus, minus in TRADES:
        check_trade(data, plus, minus)
        vectors.append(list(accumulate((t in plus)-(t in minus) for t in range(HORIZON))))
    rank = len(_echelon(_events(data, augmented=True)))
    assert rank+len(vectors) == len(data)

    def dot(u, v):
        return sum(a*b for a, b in zip(u, v))

    system = [[dot(u, v) for v in vectors]+[sum(u)] for u in vectors]
    weights = _solve(system)
    return sum(a*sum(v) for a, v in zip(weights, vectors))


def _kernel(events, length):
    """Basis of the binary kernel of a collection of bit rows."""
    pivots = _echelon(events)
    ordered = sorted(pivots)
    for i in range(length):
        if i not in pivots:
            x = 1 << i
            for j in ordered:
                if (pivots[j] & x).bit_count() & 1:
                    x |= 1 << j
            yield x


def boolean_search(augmented=False):
    """Check all possible binary change sets. Each forces a unique sign order."""
    data = window()
    events = _events(data, augmented)
    length = len(data)
    basis = list(_kernel(events, length))
    union = 0
    for b in basis:
        union |= b
    tests = sorted({e & union for e in events}, key=int.bit_count)
    tests = [e for e in tests if e]
    state = 0
    for i in range(1, 1 << len(basis)):
        state ^= basis[(i & -i).bit_length()-1]
        parity = state
        k = 1
        while k < length:
            parity ^= parity << k
            k *= 2
        plus, minus = state & parity, state & ~parity
        if all((e & plus).bit_count() == (e & minus).bit_count() for e in tests):
            return len(basis), state
    return len(basis), None


def augmented_rank(remainder):
    """Dimension over the rationals for arbitrary n=16q+remainder, q>=1."""
    if type(remainder) is not int or not 0 <= remainder < 16:
        raise ValueError("use a residue modulo sixteen")
    data = initial_history(16+remainder)
    return len(_echelon(_events(data, augmented=True)))
