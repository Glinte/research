"""One output letter per tick for all the first components in a single gap."""

from functools import lru_cache

from carry_return_activation import piles, positions
from local_history import inverse
from rank_cover import contacts, step


def first(row, seen):
    """First component on the final row with this contact union."""
    stop = (seen + 2) & ~seen
    return row[:stop.bit_length()-1]


def marks(rows):
    """Yield each tick's qualifying cut -> (previous contact, endpoint).

    Initial previous contacts are just before the first output.
    """
    n = len(rows[0])
    last = [-1]*n
    for t, row in enumerate(rows):
        mask = contacts(row)
        before = last.copy()
        for a in range(1, n):
            if mask >> a & 1:
                last[a] = t
        out = {}
        for a in range(1, n):
            if mask >> a & 1:
                b = next((b for b in range(1, n)
                          if last[b] <= before[a]), n)
                if b > a:
                    out[a] = before[a], row[:b]
        yield out


def widest(events):
    return max((row for _, row in events.values()), key=len, default=(0,))


def word(rows):
    return tuple(map(widest, marks(rows)))


def previous(row):
    return positions(inverse(piles(row)))


def decode(code, length):
    """Recover the last row of the first component from a widest letter."""
    row, offset = code
    for _ in range(offset):
        row = previous(row)
    seen = contacts(row)
    for _ in range(length-1):
        row = step(row)
        seen |= contacts(row)
    return first(row, seen)


def anchor(segment):
    """Widest letter and its offset in the given nonempty factor."""
    i = max(range(len(segment)), key=lambda j: len(segment[j]))
    return segment[i], i


@lru_cache(maxsize=4096)
def orbit_word(row):
    """Literal marked orbit starting at row. Use a warmup lap for the past."""
    orbit = [row]
    x = step(row)
    while x != row:
        orbit.append(x)
        x = step(x)
    return word(orbit+orbit)[len(orbit):]


def replay(code, length):
    """Replay the marked word when no first-contact correction is needed."""
    row, offset = code
    cycle = orbit_word(row)
    return tuple(cycle[(i-offset) % len(cycle)] for i in range(length))


def intrinsic(rows):
    """Use the isolated cycle of the component over the whole interval."""
    seen = 0
    for row in rows:
        seen |= contacts(row)
    start = first(rows[0], seen)
    return replay((start, 0), len(rows))
