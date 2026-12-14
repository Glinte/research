"""Trace a positive pile and code the prefix swept out by its path."""

from typing import NamedTuple

from arithmetic_return_family import inverse_sweep
from rank_ordered_capacity import Run, compress
from snaperz import sweep


class Crossing(NamedTuple):
    prefix: tuple
    suffix: tuple
    batch: int
    runs: tuple[Run, ...]


def record(row, i, steps, paired=False):
    """Return the record, or None if the selected pile dies in this interval."""
    x = row
    if not x[i]:
        return None
    j = i
    word = []
    for _ in range(steps):
        if j+1 < len(x) and x[j+1]:
            word.append("+" if j and x[j-1] else "0")
        elif x[j] > 1:
            j += 1
            word.append("1")
        else:
            return None
        x = inverse_sweep(x)
        assert x[j]

    batch = 1 + paired
    phase = 1-row[0] % 2
    excess = sum(row[:i])-i
    runs = []
    for bits in "".join(word).split("+"):
        trim = int(paired and phase == excess % 2)
        runs.append(compress(bits, batch, trim))
        phase ^= (len(bits)+1) % 2
        excess += 1
    return Crossing(row[:i], x[j:], batch, tuple(runs))


def recover(code):
    """Recover both full endpoint rows from the stated record data."""
    v = code.prefix
    duration = 0
    for i, (left, waits, gaps, right) in enumerate(code.runs):
        if i:
            assert v[-1] > 0
            v = inverse_sweep(v[:-1] + (v[-1]+1,))
            duration += 1
        middle = "0"*waits + "".join("1" + "0"*(g-1) for g in gaps)
        for step in left + "".join(c*code.batch for c in middle) + right:
            if step == "1":
                v += (1,)
            else:
                assert not v or not v[-1]
            v = inverse_sweep(v)
            duration += 1
    end = v + code.suffix
    start = end
    for _ in range(duration):
        start = sweep(start)
    return start, end


def excess_ages(row, ages):
    """Age of each current positive excess, incremented along its unique path."""
    live = [-1]*len(row)
    for i, size in enumerate(row):
        if size == 0:
            continue
        if i+1 < len(row) and row[i+1]:
            if size > 1 or i == 0 or not row[i-1]:
                live[i] = ages[i]+1
        elif size > 2:
            live[i+1] = ages[i]+1
    return live


def witness(before, mask, after, i):
    """False certifies zero excess, True certifies positive support."""
    if (mask >> i) & 3 or (before >> (i+1)) & 1:
        return True
    return bool(i and (before >> (i-1)) & 3 == 1 and (after >> (i+1)) & 1)


def certify(masks, i):
    """Read from the most recent mask backward. None requests a longer past.

    Return the excess of site i on the row of masks[-1]. Exterior bits vanish.
    """
    bias = floor = 0
    for t in range(len(masks)-2, 0, -1):
        m = masks[t]
        if (m >> (i+1)) & 1:
            bias += 1-((m >> i) & 1)
        elif i == 0 or (m >> i) & 1:
            return max(bias, floor)
        else:
            floor = max(floor, bias)
            bias -= 1
            i -= 1
        if not witness(masks[t-1], m, masks[t+1], i):
            return max(bias, floor)
    return None
