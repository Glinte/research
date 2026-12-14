"""Recover a rank interval from two anchor histories and a narrow section."""

from collections import deque


def narrowest(left, right, distance):
    """Return span and two times. Both endpoints use the same output window."""
    if not left or len(left) != len(right) or distance < 1:
        raise ValueError("two nonempty histories of equal length and positive distance")
    pending = deque()
    best = None
    for i, x in enumerate(left):
        while pending and pending[0] < i - distance:
            pending.popleft()
        while pending and right[pending[-1]] > right[i]:
            pending.pop()
        pending.append(i)
        j = pending[0]
        candidate = right[j] - x, i, j
        if best is None or candidate < best:
            best = candidate
    return best


def sample(rows, a, b):
    """Zero-based endpoint indices. Include both anchors, returning relative data."""
    left = tuple(x[a] for x in rows)
    right = tuple(x[b] for x in rows)
    span, i, j = narrowest(left, right, b - a)
    section = tuple(rows[max(i - r, j)][a + r] - left[i] for r in range(1, b - a))
    return left, right, span, section


def recover(left, right, span, section):
    """Undo the staggered section in reverse time, right to left within a tick."""
    d = len(section) + 1
    expected, i, j = narrowest(left, right, d)
    if span != expected or tuple(sorted(section)) != section:
        raise ValueError("inconsistent section")
    x = [left[i], *(left[i] + v for v in section), right[j]]
    for t in range(i, 0, -1):
        x[0] = left[t]
        x[d] = right[t - 1]
        for r in range(d - 1, 0, -1):
            if max(i - r, j) < t:
                continue
            gap = x[r] - x[r - 1]
            if gap == 1:
                x[r] -= 1
            elif gap == 0 and x[r] < x[r + 1]:
                x[r] += 1
    x[0] = left[0]
    return tuple(x)


def uneven_sample(rows, times):
    """Encode an isolated rank range. Keep moves only at unmatched times."""
    data = tuple(rows[t][i] for i, t in enumerate(times))
    seams = []
    for i, (s, t) in enumerate(zip(times, times[1:])):
        # A step at rank i needs the old successor, at i+1 the new predecessor.
        rank = i if s < t else i + 1
        stop = t if s < t else s - 1
        seams.append(tuple(rows[u][rank] - rows[u - 1][rank]
                           for u in range(min(s, t) + 1, stop + 1)))
    return data, tuple(seams)


def uneven_recover(times, data, seams):
    """Recover the initial row with the free exterior convention."""
    traces = []
    for i, (s, t) in enumerate(zip(times, times[1:])):
        y = data[i if s < t else i + 1]
        trace = []
        for move in seams[i]:
            y += move
            trace.append(y)
        traces.append(trace)
    x = list(data)
    for t in range(max(times), 0, -1):
        for i in range(len(x) - 1, 0, -1):
            if times[i] < t:
                continue
            left = (x[i - 1] if times[i - 1] >= t else
                    traces[i - 1][t - times[i - 1] - 1])
            if i + 1 == len(x):
                right = x[i] + 1
            else:
                right = (x[i + 1] if times[i + 1] >= t - 1 else
                         traces[i][t - times[i + 1] - 2])
            gap = x[i] - left
            if gap == 1:
                x[i] -= 1
            elif gap == 0 and x[i] < right:
                x[i] += 1
    return tuple(x)
