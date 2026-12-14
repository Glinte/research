"""Short windows of paired bits between positive saturation levels."""

from functools import cache
from itertools import product

from carry_return_resets import predecessors
from height_rows import back, local
from mass_kernel_release import high_bound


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


def rank_saving(gap):
    """Paired bits saved by comparing ranks in a strip of gap levels."""
    if type(gap) is not int or gap < 2 or gap % 2:
        raise ValueError("use a positive even marker gap")
    ticks = saving = 0
    while ticks < gap//2:
        ticks += max(1, high_bound(ticks))
        saving += 1
    return saving


def _trial(bits, half, length):
    """Periodic continuation, rejected only on forced local violations."""
    # A nonconstant word of odd period avoids every loss of period.
    word = bits+(0, 1)+(0,)*(1-len(bits) % 2)
    column = tuple(v for a in word for v in (1, 2*a))
    odd = []
    row = []
    for remaining in reversed(range(half+1)):
        if max(column[:2]) > remaining+2:
            return None
        odd.append(column)
        if remaining < half:
            row.append(column[0])
        even = back(column)
        row.append(even[0])
        if remaining:
            column = back(even)
    if (any(v != 1 for v in column[:2*length:2])
            or any(v > 2 for v in column[1:2*length:2])):
        return None
    lower_bits = tuple(v//2 for v in column[1:2*length:2])
    return odd, (lower_bits, tuple(reversed(row)))


def _loser(first, second):
    """Eliminate one of two trials with distinct answers, by Sections 16–17."""
    previous = None
    run = 0
    for t, (a, b) in enumerate(zip(first, second)):
        remaining = len(first)-1-t
        i = next(i for i, v in enumerate(a) if v != b[i])
        small = min(a[i], b[i])
        rank = (i+1+small)//2
        high = int(a[i] < b[i])
        if previous == rank+2:
            run += 1
            if run+1 > high_bound(remaining):
                return high
        else:
            run = 0
        if i < 2:
            if small > remaining:
                return high
            break
        previous = rank
    raise AssertionError("insufficient rank saving")


def recover(bits, gap):
    """Recover a lower marker prefix and a row from a promised upper prefix.

    The upper bits start at an odd phase. The row lists the heights at
    that phase in increasing level order, including both markers. See
    Sections 16–17 of height-rows.md for the polynomial comparison algorithm.
    """
    bits = tuple(bits)
    saving = rank_saving(gap)
    length = len(bits)-gap+saving
    if length < 1 or any(v not in (0, 1) for v in bits):
        raise ValueError("a longer binary marker prefix is required")
    # All survivors so far give the same answer. Keep even duplicate
    # answers, as a particular representative can fail a later comparison.
    survivors = []
    answer = None
    for tail in product(range(2), repeat=saving+1):
        trial = _trial(bits+tail, gap//2, length)
        if trial is None:
            continue
        odd, result = trial
        while survivors and result != answer:
            other, _ = _trial(bits+survivors[-1], gap//2, length)
            if _loser(odd, other) == 0:
                break
            survivors.pop()
        else:
            survivors.append(tail)
            answer = result
    if not survivors:
        raise ValueError("no compatible marker prefix")
    return answer
