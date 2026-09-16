"""Small, standalone checks for the Snaperz recognition/review packet.

No imports from the research repository or third-party packages. These are
finite checks, not an independent expert review or an asymptotic proof.
"""

from itertools import combinations
from math import comb
import json


def valid(x):
    return (bool(x) and all(a >= 0 for a in x) and sum(x) == len(x)
            and all(sum(x[:k]) >= k for k in range(1, len(x) + 1)))


def catalan_states(n):
    # Stars-and-bars enumeration, followed by the prefix filter.
    for bars in combinations(range(2 * n - 1), n - 1):
        cuts = (-1,) + bars + (2 * n - 1,)
        x = tuple(cuts[i + 1] - cuts[i] - 1 for i in range(n))
        if valid(x):
            yield x


def gate(x, i, inverse=False):
    y = list(x)
    a, b = y[i:i + 2]
    if inverse:
        y[i:i + 2] = ((0, b) if a == 0 else (1, a - 1) if b == 0 else (a + 1, b - 1))
    else:
        y[i:i + 2] = ((0, b) if a == 0 else (b + 1, 0) if a == 1 else (a - 1, b + 1))
    return tuple(y)


def sweep(x):
    for i in range(len(x) - 1):
        x = gate(x, i)
    return x


def cumulative_gate(x, i):
    s = [0] + [sum(x[:k]) for k in range(1, len(x) + 1)]
    j = i + 1
    if s[j] == s[j - 1]:
        pass
    elif s[j] == s[j - 1] + 1:
        s[j] = s[j + 1]
    else:
        s[j] -= 1
    return tuple(s[k + 1] - s[k] for k in range(len(x)))


def inverse_whirl(x, i):
    """Cycle down through ALL legal cumulative-coordinate values."""
    s = [0] + [sum(x[:k]) for k in range(1, len(x) + 1)]
    j = i + 1
    low = max(j, s[j - 1])
    s[j] = s[j + 1] if s[j] == low else s[j] - 1
    return tuple(s[k + 1] - s[k] for k in range(len(x)))


def orbit(n):
    root = (n,) + (0,) * (n - 1)
    xs, x = [], root
    while not xs or x != root:
        xs.append(x)
        x = sweep(x)
        assert len(xs) <= comb(2 * n, n) // (n + 1)
    return xs


def pulse(x):
    """Full P=12 model, retaining the extender block as an extra unit."""
    y = list(x)
    for i in range(len(y) - 1):
        a, b = y[i:i + 2]
        if a == 0:
            continue
        if any(y[i + 1:]):
            y[i:i + 2] = (b + 1, 0) if a == 1 else (a - 1, b + 1)
        elif a == 1:
            pass
        elif a == 2:
            y[i:i + 2] = (1, b + 1)
        else:
            y[i:i + 2] = (a - 2, b + 2)
    return tuple(y)


def check():
    local_checks = 0
    domains = []
    for n in range(1, 9):
        xs = list(catalan_states(n))
        assert len(xs) == comb(2 * n, n) // (n + 1)
        assert set(map(sweep, xs)) == set(xs)
        for x in xs:
            for i in range(n - 1):
                y = gate(x, i)
                assert valid(y) and gate(y, i, inverse=True) == x
                assert y == cumulative_gate(x, i)
                local_checks += 1
        domains.append(dict(n=n, states=len(xs)))

    rows = []
    for n in range(1, 25):
        xs = orbit(n)
        p = len(xs)
        epsilon = int(p % 2 == 0 and xs[p // 2][-1] > 0)
        count = (1 + epsilon) * p - n + 1
        x, target = (1,) * (n + 1), (n + 1,) + (0,) * n
        for t in range(1, count + 1):
            x = pulse(x)
            assert (x == target) == (t == count)
        rows.append(dict(n=n, period=p, epsilon=epsilon, pulses=count))

    unseen = set(catalan_states(4))
    cycles = []
    while unseen:
        x = start = min(unseen)
        cycle = []
        while x in unseen:
            unseen.remove(x)
            cycle.append(x)
            x = sweep(x)
        assert x == start
        cycles.append(cycle)
    assert sorted(map(len, cycles)) == [3, 5, 6]
    witness = (2, 0, 1)
    assert gate(witness, 1) == witness
    assert inverse_whirl(witness, 1) == (2, 1, 0)
    return dict(domain_checks=domains, local_gate_inverse_and_coordinate_checks=local_checks,
                physical_comparisons=rows, n4_cycles=cycles,
                ordinary_whirling_mismatch=dict(state=witness, zero_based_gate=1,
                    snaperz=gate(witness, 1), inverse_whirling=inverse_whirl(witness, 1)),
                scope='Finite checks only; no external review or general complexity conclusion')


if __name__ == '__main__':
    print(json.dumps(check(), indent=2))
