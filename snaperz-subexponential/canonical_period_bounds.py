"""Certified canonical period bounds from nondeterministic prefix projections.

The abstraction permits a different admissible hidden suffix at each step.
Its shortest root cycle is therefore a LOWER bound, not an exact period.
The reachable abstract component contains every prefix on the true orbit;
counting its Catalan completions gives an UPPER bound after closure.
"""

from collections import deque
from math import comb

from snaperz import catalan_number, sweep


def completion_count(n, prefix):
    """Number of Catalan completions, using the ballot-triangle formula."""
    if not 0 <= len(prefix) <= n or any(a < 0 for a in prefix):
        return 0
    partial = 0
    for length, a in enumerate(prefix, 1):
        partial += a
        if partial < length:
            return 0
    remaining = n - len(prefix)
    height = partial - len(prefix)
    if not 0 <= height <= remaining:
        return 0
    numerator = (height + 1) * comb(2 * remaining - height, remaining)
    answer, remainder = divmod(numerator, remaining + 1)
    assert remainder == 0
    return answer


def prefix_successors(n, prefix):
    """Exact one-sweep prefix images of ALL admissible full completions."""
    width = len(prefix)
    if width == n:
        yield sweep(prefix)
        return
    swept = sweep(prefix)
    carry = swept[-1]
    if carry == 0:
        yield swept
    elif carry >= 2:
        yield swept[:-1] + (carry - 1,)
    else:
        remaining = n - sum(prefix)
        minimum = remaining if width == n - 1 else max(0, width + 1 - sum(prefix))
        for b in range(minimum, remaining + 1):
            yield swept[:-1] + (b + 1,)


def elementary_lower(n):
    if n <= 2:
        return n
    # After n-1 sweeps the state is all ones. Its rightmost unit needs
    # at least n-1 further sweeps to reach the root: each sweep moves
    # a given unit left by at most one cell. See prefix-flow-obstruction.md.
    return 2*n-2


def alternating_checkpoint(n):
    """A_n^n R_n, obtained by the injection-power identity."""
    if n < 1:
        raise ValueError("positive length required")
    return (2, 0) * (n // 2) + ((1,) if n % 2 else ())


def prefix_bounds(n, width, max_nodes=100000, max_edges=1000000):
    if n < 1 or not 1 <= width <= n or max_nodes < 1 or max_edges < 1:
        raise ValueError("positive length, valid prefix width and positive budgets required")
    root = (n,) + (0,) * (width - 1)
    distance = {root: 0}
    queue = deque([root])
    shortest = None
    edges = 0
    limit = None
    while queue and limit is None:
        state = queue.popleft()
        depth = distance[state]
        for target in prefix_successors(n, state):
            if edges >= max_edges:
                limit = "edge_limit"
                break
            edges += 1
            if target == root and shortest is None:
                shortest = depth + 1
            if target not in distance:
                if len(distance) >= max_nodes:
                    limit = "node_limit"
                    break
                distance[target] = depth + 1
                queue.append(target)
    lower = max(elementary_lower(n), shortest or 1)
    upper = catalan_number(n)
    if limit is None:
        assert shortest is not None
        upper = sum(completion_count(n, p) for p in distance)
    assert lower <= upper
    result = {"length": n, "prefix_width": width,
              "status": limit or "closed", "period_lower": lower,
              "period_upper": upper, "abstract_shortest_return": shortest,
              "abstract_nodes": len(distance), "abstract_edges": edges,
              "catalan_bound": catalan_number(n)}
    result["pulses_lower"] = lower - n + 1
    result["pulses_upper"] = 2 * upper - n + 1
    return result


def exclude_short_cycles(n, fixed_counts):
    """Improve the state-count upper bound using exact F_n(t), t<=n.

    fixed_counts[t] is #{x: A_n^t(x)=x}. The values must be supplied by
    an exact counting algorithm; this routine only performs inversion.
    """
    maximum = len(fixed_counts) - 1
    if n < 3 or maximum > n:
        raise ValueError("require n>=3 and a short-period cutoff at most n")
    primitive_states = [0] * (maximum + 1)
    for t in range(1, maximum + 1):
        primitive_states[t] = fixed_counts[t] - sum(
            primitive_states[d] for d in range(1, t) if t % d == 0)
        if primitive_states[t] < 0 or primitive_states[t] % t:
            raise ValueError("inconsistent periodic-point counts")
    excluded = sum(primitive_states)
    upper = catalan_number(n) - excluded
    assert upper >= elementary_lower(n)
    return {"length": n, "cutoff": maximum, "excluded_states": excluded,
            "period_lower": elementary_lower(n), "period_upper": upper,
            "catalan_bound": catalan_number(n)}
