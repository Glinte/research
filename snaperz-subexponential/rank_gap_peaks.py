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
