"""Local reset words and their shorter records. See rank-section-restarts.md."""

import sys
from itertools import groupby

from snaperz import sweep
from test_rank_block_mass import lap


def horizons(n):
    """All-one erasure times below n in one literal run."""
    row = (1,) * (n - 1)
    remaining = list(range(n))
    lengths = [0] * n
    while row:
        row = sweep(row)
        for i, size in enumerate(remaining):
            if size:
                lengths[i] += 1
                remaining[i] -= int(row[size - 1] > 0)
        if row[-1]:
            row = row[:-1]
    return lengths


def reset(x, i, lengths):
    """Return zero or the duration of a forced positive-start block."""
    assert x[i] and (i == 0 or x[i - 1] == 0)
    if i + 1 == len(x) or not x[i + 1]:
        if x[i] == 1:
            return 1
        r = 1
        while r < x[i] - 1 and not x[i + 1 + r]:
            r += 1
        return lengths[r]
    return 0


def record(word):
    """Keep (preceding zeros, duration) at each uncovered positive entry."""
    t = zeros = 0
    result = []
    while t < len(word):
        if word[t]:
            result.append((zeros, word[t]))
            t += word[t]
            zeros = 0
        else:
            t += 1
            zeros += 1
    return result


def recover(entries, size, dictionary=()):
    """For the root suffix, use the already expanded prefix as dictionary."""
    out = []
    for zeros, h in entries:
        out.extend([0] * zeros)
        source = dictionary or out
        assert len(source) >= h - 1
        tail = source[: h - 1]
        out.append(h)
        out.extend(tail)
    if len(out) < size:
        out.extend([0] * (size - len(out)))
    return out[:size]


def sources(rows, lengths):
    """All maximal 01 intervals. None contains the packed root."""
    for i in range(1, len(lengths)):
        for active, group in groupby(rows, lambda x, j=i: x[j - 1] == 0 and x[j] > 0):
            if active:
                yield [reset(x, i, lengths) for x in group]


def sections(rows):
    """Visit times, excesses and lengths of the empty prefix after the head."""
    for t, x in enumerate(rows):
        if x[0] < 17 or any(x[1:17]):
            continue
        q = next((i - 1 for i in range(17, len(x)) if x[i]), len(x) - 1)
        yield t, x[0] - 16, q


def retained(visits, lengths):
    """Skip the root. Keep the visits outside preceding forced blocks."""
    end = 1
    for t, c, q in visits:
        if t >= end:
            yield c, q
            end = t + lengths[q]


def overlaps(template):
    """Possible positive overlaps of two equal-radius neighborhoods."""
    return [
        j for j in range(1, len(template) + 1) if template[-j:] == template[-j:][::-1]
    ]


def measure(n):
    rows = lap(n)
    lengths = horizons(n)
    root = [reset(x, 0, lengths) for x in rows[1:]]
    entries = record(root)
    assert recover(entries, len(root)) == root
    longest = 0
    largest = 0
    for word in sources(rows, lengths):
        code = record(word)
        assert recover(code, len(word), root) == word
        longest = max(longest, len(word))
        largest = max(largest, len(code))
    return n, len(rows), sum(h > 0 for h in root), len(entries), longest, largest


if __name__ == "__main__":
    for arg in sys.argv[1:]:
        print(*measure(int(arg)), flush=True)
