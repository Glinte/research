"""Count Catalan states fixed by a prescribed number of sweeps.

The transfer frontier has size depending on the temporal period, not the
spatial width.  No Catalan states or complete orbits are enumerated.
"""

from collections import Counter, defaultdict, deque
from functools import lru_cache


def column_choices(period, incoming, required):
    """Generate legal temporal columns by a local walk, not an alphabet power."""
    def allowed(position, value):
        return 0 <= value <= period and required[position] in (-1, value)

    def visit(occupancy, outgoing, following):
        r = len(occupancy) - 1
        before = occupancy[-1] + incoming[r]
        if before < 0:
            return
        if r == period - 1:
            choices = (occupancy[0],)
        elif before == 0:
            choices = (0,)
        elif before == 1:
            choices = range(1, period + 1)
        else:
            choices = (before - 1,)
        for next_value in choices:
            if not allowed((r + 1) % period, next_value):
                continue
            flux = before - next_value
            if (before == 0 and flux != 0) or (before == 1 and flux > 0):
                continue
            if before >= 2 and flux != 1:
                continue
            next_outgoing = outgoing + (flux,)
            next_following = following + (-flux if before == 1 else -1,)
            if r == period - 1:
                yield next_outgoing, next_following, occupancy[0]
            else:
                yield from visit(occupancy + (next_value,), next_outgoing,
                                 next_following)

    for first in range(period + 1):
        if allowed(0, first):
            yield from visit((first,), (), ())


@lru_cache(maxsize=None)
def transfer_graph(period):
    if period < 1:
        raise ValueError("period must be positive")
    zero = (0,) * period
    initial = (zero, (-1,) * period)
    pending = deque([initial])
    indices = {initial: 0}
    rows = []
    frontiers = []
    while pending:
        state = pending.popleft()
        incoming, required = state
        frontiers.append(state)
        row = Counter()
        for outgoing, next_required, first in column_choices(period, incoming, required):
            target = (outgoing, next_required)
            if target not in indices:
                indices[target] = len(indices)
                pending.append(target)
            row[indices[target], first - 1] += 1
        rows.append(tuple((target, increment, multiplicity)
                          for (target, increment), multiplicity in row.items()))
    accepting = frozenset(i for i, (flux, required) in enumerate(frontiers)
                          if flux == zero and all(value <= 0 for value in required))
    return tuple(rows), accepting, tuple(frontiers)


def fixed_counts(max_width, period):
    """Return F_L(period) for 0 <= L <= max_width; F_0 is the empty state."""
    if max_width < 0:
        raise ValueError("width must be nonnegative")
    rows, accepting, _ = transfer_graph(period)
    current = {(0, 0): 1}
    counts = [1]
    for width in range(1, max_width + 1):
        following = defaultdict(int)
        for (source, height), number in current.items():
            for target, increment, multiplicity in rows[source]:
                next_height = height + increment
                if next_height >= 0:
                    following[target, next_height] += number * multiplicity
        current = following
        counts.append(sum(current.get((target, 0), 0) for target in accepting))
    return counts


@lru_cache(maxsize=None)
def primitive_cycle_counts(max_width, period):
    """Count cycles of primitive period exactly period, by divisor subtraction."""
    fixed = fixed_counts(max_width, period)
    for divisor in range(1, period):
        if period % divisor == 0:
            shorter = primitive_cycle_counts(max_width, divisor)
            fixed = [a - divisor * b for a, b in zip(fixed, shorter)]
    assert all(value % period == 0 for value in fixed)
    return tuple(value // period for value in fixed)


def period_three_fixed_count(width):
    """F_width(3), using x^4 = x^3 + 3 and binary polynomial powering."""
    if width < 0:
        raise ValueError("width must be nonnegative")

    def multiply(left, right):
        coefficients = [0] * 7
        for i, a in enumerate(left):
            for j, b in enumerate(right):
                coefficients[i + j] += a * b
        for i in range(6, 3, -1):
            coefficients[i - 1] += coefficients[i]
            coefficients[i - 4] += 3 * coefficients[i]
        return coefficients[:4]

    result = [1, 0, 0, 0]
    power = [0, 1, 0, 0]
    while width:
        if width & 1:
            result = multiply(result, power)
        power = multiply(power, power)
        width //= 2
    return result[0] + result[1]


def period_three_cycle_count(width):
    """Number of cycles of primitive period three at a given width."""
    count = period_three_fixed_count(width)
    return (count - int(width in (0, 1))) // 3


def period_three_graph_certificate():
    """Prove the recurrence using the entire reachable height-expanded graph.

    Fourteen vanishing Krylov observations imply all subsequent observations
    vanish by Cayley--Hamilton. This verifies a graph identity, not a fit to
    an initial segment of numerical counts.
    """
    rows, accepting, _ = transfer_graph(3)
    pending = deque([(0, 0)])
    indices = {(0, 0): 0}
    expanded = []
    while pending:
        source, height = pending.popleft()
        row = []
        for target, increment, multiplicity in rows[source]:
            if height + increment < 0:
                continue
            state = (target, height + increment)
            if state not in indices:
                indices[state] = len(indices)
                pending.append(state)
            if len(indices) > 14:
                raise AssertionError("period-three height graph no longer closes")
            row.append((indices[state], multiplicity))
        expanded.append(row)

    def apply(vector):
        return [sum(m * vector[target] for target, m in row) for row in expanded]

    indicator = [int(state in accepting and height == 0) for state, height in indices]
    powers = [indicator]
    for _ in range(4):
        powers.append(apply(powers[-1]))
    assert [vector[0] for vector in powers[:4]] == [1, 1, 0, 0]
    remainder = [d - c - 3 * a for a, c, d in zip(powers[0], powers[3], powers[4])]
    for _ in range(len(expanded)):
        assert remainder[0] == 0
        remainder = apply(remainder)
    return {"expanded_states": len(expanded),
            "maximum_height": max(height for state, height in indices),
            "numerator": [1, 0, -1], "denominator": [1, -1, 0, 0, -3],
            "initial_counts": [1, 1, 0, 0]}


if __name__ == "__main__":
    import argparse
    import json
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("period", type=int)
    parser.add_argument("--max-width", type=int, default=100)
    arguments = parser.parse_args()
    rows, accepting, _ = transfer_graph(arguments.period)
    print(json.dumps({"period": arguments.period,
                      "max_width": arguments.max_width,
                      "frontier_states": len(rows),
                      "transitions": sum(map(len, rows)),
                      "accepting_states": len(accepting),
                      "fixed_counts": fixed_counts(arguments.max_width, arguments.period)}))
