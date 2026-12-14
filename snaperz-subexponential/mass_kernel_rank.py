"""Literal comparisons of marked site blocks and rank contact endpoints."""

from bisect import bisect_left
from collections import Counter
from math import log1p

from mass_kernel_blocks import blocks
from peak_gap_code import decode
from rank_release_images import Lap
from snaperz import sweep


def charges(n):
    """Assign each distinct charged block to a first rank cover endpoint."""
    lap = Lap(n)
    rows = lap.rows+[lap.rows[0]]
    seen = set()
    for block in blocks(n):
        if block.digits in seen:
            continue
        seen.add(block.digits)
        start = len(lap.masks)+block.phase
        arrival = start+1+len(block.digits)+sum(block.digits)
        a = bisect_left(rows[start], block.left)
        b = a+sum(block.state)
        mask = 0
        for t in range(start, arrival):
            mask |= lap.masks[t]
        assert not mask & (1 << a)
        assert all(mask & (1 << i) for i in range(a+1, b))
        while b < n and mask & (1 << b):
            b += 1
        pending = (1 << b)-(1 << (a+1))
        for t in range(start, arrival):
            pending &= ~lap.masks[t]
            if not pending:
                y = rows[t+1][a:b]
                yield block, tuple(v-y[0] for v in y)
                break
        else:
            raise AssertionError("marker arrived before a required contact")


def prefix(digits):
    return decode((1,)+sum(((0,)*v+(1,) for v in digits), ()))


def sample_rows(n, table):
    """A sufficient set of occupancy rows from a completed DebitWall table.

    The proof only needs the size of the set. This literal check decodes unary
    strings and sweeps to the first injection, so it can take a long time.
    """
    yield (n,)
    for (m, digits), path in table.single.items():
        p = prefix(digits)
        row = p+(m-sum(p),)
        yield row
        row = sweep(row)
        yield row
        for _ in range(path.ticks-path.positive-1):
            row = sweep(row)
        for _ in range(m-path.end.birth[-1]+1):
            yield row[:-1]+(n-sum(row[:-1]),)
            row = sweep(row)
        p = prefix(path.end.digits)
        yield p+(n-sum(p),)
    for digits, paths in table.powers.items():
        yield prefix(digits)+(1,)
        p = prefix(paths[0].end.digits)
        yield p+(n-sum(p),)


def _relative(row, left, right):
    return tuple(i-row[left] for i in row[left:right])


def anchor_parts(outputs, cut):
    """Three Catalan factors encoding a first cover endpoint.

    The nonempty list of position rows uses the same range throughout.
    Cut is the number of ranks to the left of any last contact. The
    returned bit indicates whether the encoded row needs replay to it.
    """
    w = len(outputs[0])
    a = (cut+1)//2 if 2*cut >= w else cut+1+(w-cut)//2
    t = max(range(len(outputs)), key=lambda k: outputs[k][a-1])
    replay = t+1 < len(outputs)
    b = cut+int(replay)
    i, j = sorted((a, b))
    x = outputs[t]
    return replay, (_relative(x, 0, i), _relative(x, i-1, j), _relative(x, j-1, w))


def _mask(left, size):
    return ((1 << size)-1) << left


def _first(mask):
    return (mask & -mask).bit_length()-1


def empty_visit(path, left, size):
    """Extract simultaneous pebbles from a line initially empty.

    The line starts at zero-based index left and size is a power of eight.
    Input masks include a visit to its rightmost vertex. Return the path
    index and the pebbles, from the largest scale to the smallest.
    """
    assert not path[0] & _mask(left, size)
    last = 1 << (left+size-1)
    end = next(t for t, mask in enumerate(path) if mask & last)
    if size == 1:
        return end, (left,)
    d = size//8
    a = _mask(left+2*d, 2*d)
    b = _mask(left+4*d, 4*d)
    start = 1+max(t for t in range(end) if not path[t] & b)
    assert path[start] & a
    for stop in range(start+1, end+1):
        if not path[stop] & a:
            dt, rest = empty_visit(path[stop:start-1:-1], left+2*d, d)
            t = stop-dt
            return t, (_first(path[t] & b),)+rest
    dt, rest = empty_visit(path[start:end+1], left+7*d, d)
    t = start+dt
    return t, (_first(path[t] & a),)+rest


def peak_anchors(outputs):
    """Return one output index and simultaneous maxima at geometric scales."""
    maxima = tuple(map(max, zip(*outputs)))
    size = start = run = 0
    for i in range(1, len(maxima)):
        run = run+1 if maxima[i] == 1+maxima[i-1] else 0
        if run > size:
            size, start = run, i+1-run
    if not size:
        return 0, (0,)
    k, m = 0, 1
    while 8*m*(2*k+3) <= size:
        k, m = k+1, 8*m
    blocks = range(start, start+(2*k+1)*m, m)
    ranks = range(blocks.start, blocks.stop)

    def peaks(row):
        return sum(1 << i for i in ranks if row[i] == maxima[i])

    initial = peaks(outputs[0])
    for left in blocks:
        if not initial & _mask(left, m):
            break
    else:
        return 0, tuple(_first(initial & _mask(i, m)) for i in blocks[::2])

    path = [initial]
    ticks = [0]
    for t, row in enumerate(outputs[1:], 1):
        changed = peaks(row) ^ path[-1]
        while changed:
            bit = changed & -changed
            changed -= bit
            assert bit == 1 << ranks.start or path[-1] & (bit >> 1)
            path.append(path[-1] ^ bit)
            ticks.append(t)
    index, pebbles = empty_visit(path, left, m)
    t = ticks[index]
    return t, tuple(i-int(outputs[t][i] < maxima[i]) for i in pebbles)


def right_exits(lap, delay):
    """Map each E(delay) row to a longest witness (left, right, start, end).

    The rank slice is half-open. The isolated history includes both endpoint
    phases. Its final phase is immediately before the right cut closes.
    """
    if delay < 1:
        raise ValueError("the required free duration must be positive")
    latest = [0]*lap.n
    found = {}
    for end, mask in enumerate(lap.masks):
        hits = mask
        while hits:
            bit = hits & -hits
            hits -= bit
            right = bit.bit_length()-1
            start = latest[right]
            if end-start < delay:
                continue
            left = right-1
            while latest[left] > start:
                left -= 1
            if left+1 == right:
                continue
            key = _relative(lap.rows[end], left, right)
            if key not in found or found[key][3]-found[key][2] < end-start:
                found[key] = (left, right, start, end)
        while mask:
            bit = mask & -mask
            mask -= bit
            latest[bit.bit_length()-1] = end+1
    return found


def left_chains(lap, margin):
    """Counts d_c by range and maximal free interval, skipping empty chains."""
    if margin < 1:
        raise ValueError("the left margin must be positive")
    for right in range(margin+1, lap.n+1):
        for left in range(right-margin):
            exterior = (1 << left) | (1 << right)
            band = (1 << right)-(1 << (left+margin))
            seen = set()
            counts = Counter()
            missing = band
            start = origin = 0
            for t, mask in enumerate(lap.masks, 1):
                if mask & exterior:
                    if seen:
                        yield left, right, start, t-1, counts
                        counts = Counter()
                        seen.clear()
                    missing = band
                    start = origin = t
                elif missing & ~mask:
                    missing &= ~mask
                else:
                    row = _relative(lap.rows[origin], left, right)
                    if row not in seen:
                        seen.add(row)
                        counts[missing.bit_length()-1-left] += 1
                    missing = band
                    origin = t
            if seen:
                yield left, right, start, len(lap.masks), counts


def chain_maxima(lap, margin):
    """Return max sum d_c and theta, allowing different maximizing intervals."""
    size, theta = 0, 0.0
    for *_, counts in left_chains(lap, margin):
        size = max(size, sum(counts.values()))
        theta = max(theta, max(log1p(d)/c for c, d in counts.items()))
    return size, theta


def local_peaks(lap, delays=(1,)):
    """Return P under key zero and R(T) under each positive key T.

    The value is (count, left, right, start) for one maximizing rank slice
    and the phase just before its left boundary's maximal free interval.
    """
    delays = tuple(delays)
    if any(t < 1 for t in delays):
        raise ValueError("the required free durations must be positive")
    n = lap.n
    latest = [0]*(n+1)
    buckets = [{} for _ in range(n)]
    best = dict.fromkeys((0, *delays), (0, None, None, None))

    def add(key, row, left, right):
        group = buckets[left].setdefault((key, right), set())
        group.add(_relative(row, left, right))
        if len(group) > best[key][0]:
            best[key] = (len(group), left, right, latest[left])

    for t, mask in enumerate(lap.masks, 1):
        old = latest.copy()
        for b in range(1, n):
            if mask & (1 << b):
                latest[b] = t
                buckets[b].clear()
        row = lap.rows[t % len(lap.rows)]
        stack = []
        for b in range(1, n+1):
            # At a right exit use only contacts strictly before this tick.
            if latest[b] == t:
                level = old[b-1]
                for a in range(b-2, -1, -1):
                    if level <= old[b]:
                        break
                    if latest[a] < level:
                        span = t-1-max(latest[a], old[b])
                        for delay in delays:
                            if span >= delay:
                                add(delay, lap.rows[t-1], a, b)
                    level = min(level, old[a])

            # The increasing stack from rank_merge_measure.cpp enumerates
            # exactly the J ranges ending at the current output tick.
            left, prior = b-1, t
            while stack and stack[-1][0] > latest[b]:
                level, prev, left = stack.pop()
                prior = min(prior, prev)
                if prior < level:
                    add(0, row, left, b)
            if latest[b]:
                prior = min(prior, old[b])
                if stack and stack[-1][0] == latest[b]:
                    level, prev, left = stack.pop()
                    prior = min(prior, prev)
                stack.append((latest[b], prior, left))
    return best
