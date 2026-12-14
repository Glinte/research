"""High runs of the inverse sweep with no further attachments.

A retained cut stores its exact height. A high cut stores only the time
remaining before it returns to the retained region, negated.
"""

from itertools import accumulate


def threshold(rows):
    """Greatest surplus before a nonhead pile >= 2. Use -1 for none."""
    maximum = -1
    for x in rows:
        for i, mass in enumerate(accumulate(x[:-1]), 1):
            if x[i] >= 2:
                maximum = max(maximum, mass - i)
    return maximum


def pulse(width, age):
    """Excesses above the baseline at the original width, after age steps."""
    if width < 1 or age < 0:
        raise ValueError("positive width and nonnegative age required")
    return tuple(min(1 + age, width - i) if age < width + i else 0
                 for i in range(width))


def step(row, h):
    """One bounded update, or None at the first attachment above h.

    Start with n-1 interior cuts of height zero. Nonnegative entries
    are at most h. Each birth is replaced by a range of deadlines.
    """
    if h < 0:
        raise ValueError("a nonnegative threshold is required")
    out = []
    for a, b, c in zip((0,) + row, row, row[1:] + (0,)):
        if b < 0:
            out.append(a if b == -1 else b + 1)
        elif a < 0 or a == b + 1:
            out.append(b)
        elif c >= 0 and b == c + 1:
            out.append(a)
        else:
            out.append(b + 1)
    i = 0
    while i < len(out):
        if out[i] <= h:
            i += 1
            continue
        j = i + 1
        while j < len(out) and out[j] > h:
            j += 1
        if j < len(out) and out[j] < 0:
            return None
        width = j - i
        out[i:j] = range(-width, -2 * width, -1)
        i = j
    return tuple(out)


def bounded(n, h):
    """Count from the all-one section, or reject an insufficient threshold."""
    if n < 1:
        raise ValueError("positive width required")
    start = row = (0,) * (n - 1)
    p = epsilon = 0
    while True:
        p += 1
        epsilon ^= int(n > 1 and row[-1] == 0)
        row = step(row, h)
        if row is None:
            return None
        if row == start:
            return dict(period=p, epsilon=epsilon, pulses=(1 + epsilon) * p - n + 1)
