"""Recover a Catalan state from inverse zero/nonzero observations.

The solver uses affine characteristics and interval feasibility, not a
Catalan catalogue or physical trajectory search. Short ambiguous histories
return two actual compatible states. See support-history.md.
"""

from collections import Counter


class AmbiguousHistory(Exception):
    def __init__(self, left, right):
        super().__init__('support history has at least two Catalan realizations')
        self.witnesses = (left, right)


def support(state):
    return tuple(int(a > 0) for a in state)


def separating_frames(width):
    if type(width) is not int or width < 1:
        raise ValueError('positive integer width required')
    return max(1, 2 * width - 4)


def reconstruct(history, work=None):
    """Return the unique initial state, or reject with ambiguity/inconsistency.

    Rows must be consecutive supports under I=A^-1, including time zero.
    On h rows of width n, construction costs O(n*h+n) integer operations.
    Every valid history of separating_frames(n) rows is unambiguous.
    """
    history = tuple(tuple(row) for row in history)
    if not history or not history[0]:
        raise ValueError('a nonempty history of nonempty supports is required')
    n = len(history[0])
    if any(len(row) != n or any(bit not in (0, 1) for bit in row) for row in history):
        raise ValueError('equal-width binary support rows required')
    if work is None:
        work = Counter()
    lower = [int(bit) for bit in history[0]]
    upper = [n if bit else 0 for bit in history[0]]
    # Each cell is one initial occupancy plus an offset, or a constant.
    cells = [(i, 0) if bit else (None, 0) for i, bit in enumerate(history[0])]

    def shift(cell, amount):
        return cell[0], cell[1] + amount

    for t, row in enumerate(history):
        for i, (label, offset) in enumerate(cells):
            work['constraint_cells'] += 1
            exact = row[i] if i == n - 1 else (0 if not row[i] else None)
            if label is None:
                if (offset > 0) != bool(row[i]) or offset < 0 or (exact is not None and offset != exact):
                    raise ValueError('inconsistent support history')
            elif exact is None:
                lower[label] = max(lower[label], 1 - offset)
            else:
                lower[label] = max(lower[label], exact - offset)
                upper[label] = min(upper[label], exact - offset)
            if label is not None and lower[label] > upper[label]:
                raise ValueError('inconsistent support history')
        if t + 1 == len(history):
            break
        after = []
        for i in range(n):
            previous = row[i - 1] if i else 0
            if not row[i]:
                value = shift(cells[i - 1], -previous) if i else (None, 0)
            elif i == n - 1:
                value = shift(cells[i], -previous)
            elif row[i + 1]:
                value = shift(cells[i], 1 - previous)
            else:
                value = (None, 1 - previous)
            after.append(value)
            work['affine_cells'] += 1
        cells = after

    # Reachable masses of each Catalan prefix form an integer interval.
    reachable = [(0, 0)]
    for i in range(n):
        lo = max(i + 1, reachable[-1][0] + lower[i])
        hi = min(n, reachable[-1][1] + upper[i])
        work['prefix_interval_steps'] += 1
        if lo > hi:
            raise ValueError('history has no Catalan realization')
        reachable.append((lo, hi))
    if not reachable[-1][0] <= n <= reachable[-1][1]:
        raise ValueError('history has no Catalan realization of the required mass')

    def backtrack(alternate=None):
        state, mass, branch = [0] * n, n, None
        for i in range(n - 1, -1, -1):
            lo = max(reachable[i][0], mass - upper[i])
            hi = min(reachable[i][1], mass - lower[i])
            assert lo <= hi
            if lo < hi and branch is None:
                branch = i
            previous = lo + int(i == alternate)
            assert previous <= hi
            state[i], mass = mass - previous, previous
            work['backtrack_steps'] += 1
        assert mass == 0
        return tuple(state), branch

    state, branch = backtrack()
    if branch is not None:
        alternative, _ = backtrack(branch)
        raise AmbiguousHistory(state, alternative)
    return state


def grammar_bound(width, period, serialized=False):
    """Binary concatenation-rule bound for a primitive lap support word.

    Serialization is time-major (all width bits of one frame, then the
    next). For period < the separating horizon, report only the trivial
    nonnegative bound. The theorem does not cover separate cell grammars.
    """
    h = separating_frames(width)
    if type(period) is not int or period < 1:
        raise ValueError('positive integer period required')
    if h == 1 or period < h:
        return 0
    substring_length = width * h if serialized else h
    return max(0, (period + substring_length - 2) // (substring_length - 1) - 1)
