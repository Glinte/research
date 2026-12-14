"""Short windows of paired bits between positive saturation levels."""

from functools import cache
from itertools import product

from carry_return_resets import predecessors
from height_rows import local


def _extensions(b, odd):
    """Lift an open interval beginning at an even phase."""
    for initial in range(b[0]+2):
        if odd and (initial % 2 or (b[0] % 2 and initial != b[0]+1)):
            continue
        a = [initial]
        for x, y in zip(b, b[1:]):
            a.append(min(a[-1], x) if y < x else x+1-(a[-1] == x+1))
        yield tuple(a)


def ambiguity(distance):
    """Necessary ten-bit words for first disagreement one or two pairs back.

    The word lists the lower marker bits from newest to oldest, excluding
    the observed phase. The observation includes 22 levels from the marker.
    """
    if distance not in (1, 2):
        raise ValueError("use one or two pairs")

    @cache
    def histories(row, parity):
        if len(row) == 2:
            return {()}
        return {word if parity else (x[0],)+word
                for x in predecessors(row, parity)
                for word in histories(x, 1-parity)}

    def paths(a, b, x, y):
        if not len(x) % 2 and not (histories(x, 1) and histories(y, 1)):
            return
        if len(x) == 22:
            for row in (x, y):
                for w in histories(row, 1):
                    yield (row[0],)+w[:10-distance]
            return
        for u in _extensions(a, len(x) % 2):
            for v in _extensions(b, len(y) % 2):
                if u != v and u[-1] == v[-1]:
                    yield from paths(u, v, x+(u[0],), y+(v[0],))

    words = set()
    for bits in product(range(2), repeat=distance-1):
        tail = (1,)+tuple(x for v in bits for x in (2*v, 1))
        for w in paths((0,)+tail, (2,)+tail, (0, 0), (1, 2)):
            words.add(bits[::-1]+w)
    histories.cache_clear()
    return words


def rightmost(columns, phase=1):
    """Last inspected phase of each successive lift for one predecessor query.

    The columns are in increasing level order with phase zero first. The
    result keeps unreduced phase indices even when a period changes.
    """
    path = [phase]
    for column in columns[1:]:
        value = column[phase % len(column)]
        for _ in column:
            phase += 1
            if column[phase % len(column)] != value:
                break
        else:
            raise ValueError("constant lift")
        path.append(phase)
    return tuple(path)


def lower(bits, gap):
    """Recover the previous paired marker, on a promised window of its lift.

    The binary columns just above the two saturations are gap levels
    apart. The input lists their upper bits at consecutive odd phases.
    Incomplete predecessor calculations at the right determine ones
    by the zero test in height-rows.md.
    """
    if type(gap) is not int or gap < 4 or gap % 2:
        raise ValueError("use a positive saturation gap, even and at least four")
    if len(bits) < gap-1 or any(b not in (0, 1) for b in bits):
        raise ValueError("at least gap-1 paired bits are needed")
    z = tuple(b for b in bits for _ in range(2))[1:-1]
    for _ in range(gap-1):
        z = local(z)
    return tuple(int(2*i >= len(z) or z[2*i] != 0) for i in range(len(bits)-gap+2))


def choices(bits, gaps):
    """Recover bits at the first phase, using gaps in increasing level order."""
    out = [bits[0]]
    for gap in reversed(gaps):
        bits = lower(bits, gap)
        out.append(bits[0])
    return tuple(reversed(out))
