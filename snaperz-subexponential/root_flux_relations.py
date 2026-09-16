"""Root-marked partial temporal relations and an exact paired return map.

The partial relations are candidate histories, not canonical return tests.
The paired map is exact but its repeated construction has no proved
subexponential bound.
"""

from snaperz import sweep
from weighted_return import injection_power, return_step, within_return


def first_column_history(width, parts):
    """Gate-zero root history, including both endpoint occupancies.

    Parts are intermediate reset heights. Values one satisfy the raw gate
    relation but fail the Catalan two-cell prefix at that reset.
    """
    if width < 3 or any(not 1 <= h < width for h in parts):
        raise ValueError("width >=3 and intermediate heights in [1,width) required")
    history = list(range(width, 0, -1))
    for height in parts:
        history.extend(range(height, 0, -1))
    history.append(width)
    required = [-1] * (len(history) - 1)
    for time, value in enumerate(history[:-1]):
        if value == 1:
            required[time] = history[time + 1] - 1
    return {"occupancies": tuple(history), "next_cell_requirements": tuple(required),
            "flux": tuple(a - b for a, b in zip(history, history[1:])),
            "sweeps": width + sum(parts),
            "catalan_feasible": all(height >= 2 for height in parts)}


def two_column_heights_valid(width, heights):
    """Exact first-two-gate, rowwise-Catalan root relation.

    The list records section starts, beginning with width. The terminal
    width is implicit. Omitted suffix gates are not enforced.
    """
    heights = tuple(heights)
    if width < 3 or not heights or heights[0] != width:
        return False
    if any(not 2 <= height < width for height in heights[1:]):
        return False
    following = heights[1:] + (width,)
    return all(5 <= a + b <= width + 2 for a, b in zip(heights, following))


def two_column_witness(width, heights):
    """Construct Catalan rows satisfying the first two gate equations exactly."""
    heights = tuple(heights)
    if not two_column_heights_valid(width, heights):
        raise ValueError("invalid two-column root history")
    result = []
    next_heights = heights[1:] + (width,)
    for height, following in zip(heights, next_heights):
        third = following - 2
        remaining = width - height - third
        if width == 3:
            assert remaining == 0
            result.append((height, 0, third))
        else:
            result.append((height, 0, third, remaining) + (0,) * (width - 4))
        for offset in range(1, height):
            first, second = height - offset, following - 1
            third = width - first - second
            result.append((first, second, third) + (0,) * (width - 3))
    result.append((width,) + (0,) * (width - 1))
    return tuple(result)


def root_two_column_automaton(width):
    """A finite automaton of O(width**2) nodes, with one edge per sweep."""
    if width < 3:
        raise ValueError("width >=3 required")
    states = [(height, offset) for height in range(2, width + 1)
              for offset in range(height)]
    indices = {state: i for i, state in enumerate(states)}
    terminal = len(states)
    rows = [{} for _ in range(terminal + 1)]
    for (height, offset), source in indices.items():
        if offset < height - 1:
            rows[source][indices[height, offset + 1]] = 1
        else:
            for following in range(2, width + 1):
                if 5 <= height + following <= width + 2:
                    target = terminal if following == width else indices[following, 0]
                    rows[source][target] = 1
    return tuple(rows), indices[width, 0], terminal


def root_two_column_count(width, sweeps, modulus=None):
    """Count partial histories by matrix powering without iterating over time.

    A modulus permits polynomial bit cost in width and log(sweeps). Exact
    counts can themselves require Theta(sweeps) output bits.
    """
    if sweeps < 0 or (modulus is not None and modulus < 1):
        raise ValueError("nonnegative time and positive modulus required")
    matrix, initial, terminal = root_two_column_automaton(width)
    vector = {initial: 1}

    def accumulate(row, target, value):
        value += row.get(target, 0)
        if modulus is not None:
            value %= modulus
        if value:
            row[target] = value
        else:
            row.pop(target, None)

    def advance(vector, matrix):
        result = {}
        for source, count in vector.items():
            for target, multiplicity in matrix[source].items():
                accumulate(result, target, count * multiplicity)
        return result

    while sweeps:
        if sweeps & 1:
            vector = advance(vector, matrix)
        sweeps //= 2
        if sweeps:
            matrix = tuple(advance(row, matrix) for row in matrix)
    return vector.get(terminal, 0)


def paired_decode(reduced):
    reduced = tuple(reduced)
    if not reduced or reduced[0] < 1 or any(value < 0 for value in reduced):
        raise ValueError("nonnegative nonempty vector with positive head required")
    return (reduced[0] + 2, 0, 0) + reduced[1:]


def paired_return(reduced):
    """Exact return on C_m, representing width m+2 and mass m+2.

    The block uses two original weighted section returns. Injection powers
    are evaluated arithmetically, regardless of their duration.
    """
    reduced = tuple(reduced)
    paired_decode(reduced)
    u, *tail = reduced
    middle = sweep(injection_power((0,) + sweep(tail), u))
    head, *rest = middle
    return (head,) + sweep(sweep(rest)), u + 4


def triple_decode(reduced):
    """The invariant canonical section with three zeros, indexed by C_(L-3)."""
    reduced = tuple(reduced)
    if not reduced or reduced[0] < 1 or any(value < 0 for value in reduced):
        raise ValueError("nonnegative nonempty vector with positive head required")
    return (reduced[0] + 3, 0, 0, 0) + reduced[1:]


def triple_return(reduced):
    reduced = tuple(reduced)
    triple_decode(reduced)
    paired = (reduced[0] + 1, 0) + reduced[1:]
    following, weight = paired_return(paired)
    assert following[0] >= 2 and following[1] == 0
    return (following[0] - 1,) + following[2:], weight


def paired_at(reduced, time):
    """Random physical-state access within one paired arithmetic block."""
    reduced = tuple(reduced)
    paired_decode(reduced)
    y = (reduced[0], 0) + reduced[1:]
    first_duration = reduced[0] + 2
    if not 0 <= time <= first_duration + 2:
        raise ValueError("time outside the paired block")
    if time <= first_duration:
        return within_return(y, time)
    following, _ = return_step(y)
    return within_return(following, time - first_duration)


def paired_count(width, max_blocks=100000):
    """Bounded exact canonical counter; no accelerated macro-orbit claim."""
    if width < 3 or max_blocks < 1:
        raise ValueError("width >=3 and a positive block budget required")
    root = (width - 2,) + (0,) * (width - 3)
    state, period = root, 0
    for count in range(1, max_blocks + 1):
        state, weight = paired_return(state)
        period += weight
        if state == root:
            midpoint = None
            midpoint_blocks = 0
            if period % 2 == 0:
                remaining, state = period // 2, root
                while True:
                    following, weight = paired_return(state)
                    midpoint_blocks += 1
                    if remaining < weight:
                        midpoint = paired_at(state, remaining)
                        break
                    remaining -= weight
                    state = following
            epsilon = int(midpoint is not None and midpoint[-1] > 0)
            return {"status": "complete", "width": width,
                    "period": period, "paired_blocks": count,
                    "midpoint": midpoint, "epsilon": epsilon,
                    "pulses": (1 + epsilon) * period - width + 1,
                    "midpoint_blocks": midpoint_blocks}
    return {"status": "block_limit", "width": width,
            "partial_sweeps": period, "paired_blocks": max_blocks}
