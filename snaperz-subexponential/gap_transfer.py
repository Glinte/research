"""An all-width transfer on cyclic increments of inverse prefix masses.

The empty tuple starts the graph. The identically zero profile ends it.
An internal profile is a cycle of (-h) 0^a 1^b 0^(k-1) blocks. Positions
are retained unless rotation_quotient=True, which aggregates path counts.
"""

from collections import Counter
from functools import lru_cache
from itertools import accumulate, chain

from periodic_contact_transfer import ContactGraph
from root_terminal_observation import least_rotation


def blocks(word):
    """First negative offset and the list of (h,a,b,k), cyclically."""
    start = next(t for t, x in enumerate(word) if x < 0)
    w = word[start:] + word[:start]
    i, result = 0, []
    while i < len(w):
        h, j = -w[i], i+1
        while w[j] == 0:
            j += 1
        end = j
        while end < len(w) and w[end] == 1:
            end += 1
        nxt = end
        while nxt < len(w) and w[nxt] == 0:
            nxt += 1
        result.append((h, j-i-1, end-j, nxt-end+1))
        i = nxt
    return start, result


def first_profiles(period, quotient):
    """Choose the empty ticks of the second site, with no adjacent pair."""
    yield (0,)*period, 1
    pending = [((), period)]
    while pending:
        parts, length = pending.pop()
        if length:
            for part in range(2, length+1):
                if length-part != 1:
                    pending.append((parts+(part,), length-part))
            continue
        w = tuple(chain.from_iterable((1-parts[j-1],)+(1,)*(part-1)
                                      for j, part in enumerate(parts)))
        # Time zero belongs to the first block. Each distinct anchored
        # composition is visited once, even when the time word repeats.
        if quotient:
            yield w, parts[0]
        else:
            for j in range(parts[0]):
                yield w[j:]+w[:j], 1


@lru_cache(maxsize=16384)
def flags(h, a, b):
    """Feasible entrance and exit emptiness pairs, with nonempty fibers."""
    if a == 0:
        return ((int(b == 1), int(h == 1)),)
    pairs = [(0, 0)]
    if h == b == 1:
        pairs.append((1, 1))  # discharge on every tick
    if a > 1:
        if h > 1:
            pairs.append((1, 0))
        if b > 1:
            pairs.append((0, 1))
    if (a == 1 or a >= 3) and h > 1 and b > 1:
        pairs.append((1, 1))
    return tuple(pairs)


def discharges(h, a, b, first, last):
    """All allowed marked positions on the initial a ticks for this pair."""
    if not a:
        yield ()
        return
    if first and h == b == 1:
        yield tuple(range(a))
        return
    if a == 1:
        yield (0,) if first else ()
        return
    # Enumerate independent subsets between the forced endpoints.
    right = (a-1,) if last else ()
    pending = [((0,) if first else (), 1+first)]
    while pending:
        chosen, start = pending.pop()
        yield chosen+right
        for j in range(start, a-1-last):
            pending.append((chosen+(j,), j+2))


def pieces(block, first, last):
    """Next increments in order, starting at the old negative tick."""
    h, a, b, k = block
    for marks in discharges(h, a, b, first, last):
        part = [0]
        x, start = h, 0
        for j in marks:
            part.extend([1]*(j-start))
            part.append(1-x-(j-start))
            x, start = 1, j+1
        part.extend([1]*(a-start+b-1))
        part.append(1-x-(a-start))
        part.extend([0]*(k-1))
        yield part


def lifts(word):
    """Cyclic choices with polynomial delay, before the next contact test."""
    start, runs = blocks(word)
    masks = [flags(h, a, b) for h, a, b, _ in runs]
    for initial in (0, 1):
        possible = [None]*len(runs) + [{initial}]
        for i in reversed(range(len(runs))):
            possible[i] = {c for c, d in masks[i] if d in possible[i+1]}
        if initial not in possible[0]:
            continue

        def outgoing(i, c):
            for left, right in masks[i]:
                if left == c and right in possible[i+1]:
                    for part in pieces(runs[i], left, right):
                        yield part, right

        stack = [outgoing(0, initial)]
        parts = [None]*len(runs)
        while stack:
            i = len(stack)-1
            step = next(stack[-1], None)
            if step is None:
                stack.pop()
                continue
            parts[i], d = step
            if len(stack) < len(runs):
                stack.append(outgoing(i+1, d))
                continue
            w = tuple(chain.from_iterable(parts))
            yield w[-start:]+w[:-start] if start else w


def followers(word):
    """Yield the next profile or None for a failed contact."""
    # The current site is empty at each negative tick. Its outgoing
    # surplus there must be exactly one below the incoming surplus.
    offset = next(i for i, x in enumerate(word) if x < 0)
    minimum = min(accumulate(word[offset:]+word[:offset])) + 1
    for target in lifts(word):
        if min(accumulate(target[offset:]+target[:offset])) == minimum:
            yield target
        else:
            yield None


def gap_graph(period, rotation_quotient=True, max_frontiers=100000,
              max_lifts=3000000):
    """Return a complete weighted graph, or an inconclusive budget record."""
    if any(type(x) is not int or x < 1 for x in (period, max_frontiers, max_lifts)):
        raise ValueError("period and budgets must be positive integers")
    if type(rotation_quotient) is not bool:
        raise ValueError("Boolean rotation flag required")
    indices, frontiers, rows = {(): 0}, [()], []
    work = dict(lifts=0, failed_contacts=0)

    def limited(reason):
        return dict(status=reason, period_divisor=period,
                    rotation_quotient=rotation_quotient,
                    stored_frontiers=len(frontiers), completed_rows=len(rows),
                    max_frontiers=max_frontiers, max_lifts=max_lifts, work=work)

    while len(rows) < len(frontiers):
        word, row = frontiers[len(rows)], Counter()
        if not word:
            candidates = first_profiles(period, rotation_quotient)
        elif any(word):
            candidates = ((target, 1) for target in followers(word))
        else:
            candidates = ()
        for target, weight in candidates:
            if work["lifts"] == max_lifts:
                return limited("lift_budget")
            work["lifts"] += 1
            if target is None:
                work["failed_contacts"] += 1
                continue
            if rotation_quotient:
                target, _ = least_rotation(target)
            if target not in indices:
                if len(frontiers) == max_frontiers:
                    return limited("frontier_budget")
                indices[target] = len(frontiers)
                frontiers.append(target)
            row[indices[target]] += weight
        rows.append(tuple(sorted(row.items())))
    return ContactGraph(period, rotation_quotient, tuple(frontiers), tuple(rows),
                        frozenset({indices[(0,)*period]}), work)
