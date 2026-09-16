"""Constructive paths in the first-three-coordinate projection graph.

The lookahead can change independently at each projected step. These are
quotient-graph paths, NOT trajectories of a fixed full Snaperz state.
"""

from template_synthesis import gate, prefix_color
from snaperz import catalan_number


def root_color_cardinality(n):
    if n < 3:
        return catalan_number(n)
    return catalan_number(n - 1) + 3 * catalan_number(n - 2)


def prefix_step(prefix, lookahead):
    carrier = prefix[0]
    result = []
    for a in (*prefix[1:], lookahead):
        emitted, carrier = gate(carrier, a)
        result.append(emitted)
    return tuple(result)


def valid_prefix(n, prefix):
    a, b, c = prefix
    return a >= 1 and b >= 0 and c >= 0 and a + b >= 2 and 3 <= a + b + c <= n


def path_to_anchor(n, prefix):
    if n < 5 or not valid_prefix(n, prefix):
        raise ValueError("requires an admissible prefix at length at least five")
    anchor = (2, 2, 0) if prefix_color(prefix) else (1, 1, 1)
    path = []
    while prefix != anchor:
        lookahead = 2 if prefix == (2, 1, 0) else max(0, 4 - sum(prefix))
        assert max(0, 4 - sum(prefix)) <= lookahead <= n - sum(prefix)
        successor = prefix_step(prefix, lookahead)
        path.append((prefix, lookahead, successor))
        prefix = successor
        if len(path) > 4 * n + 20:
            raise AssertionError("constructive path failed to terminate within its test bound")
    return path
