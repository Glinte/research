"""First times a high interval of ranks can return to binary levels."""

from functools import lru_cache

from carry_return_resets import predecessors


def _step(row, bit, odd):
    """Advance T with the prescribed bit at the lower marker."""
    out = [bit, 1 if odd else 2*bit]
    for i in range(2, len(row)):
        a, b = row[i], row[i-1]
        out.append(min(a, b) if b == row[i-2]+1 else b+1-(a == b+1))
    return tuple(out)


def _advance(row):
    """Go from one odd phase to the next, leaving a free initial bit."""
    return _step(_step(row, row[0], False), 0, True)


def certificate(ticks, skips, extra=0):
    """Necessary row counts for an interval of ticks-skips high ranks.

    The first list counts states after each tick, grouped by the number
    of skipped ticks. At the end require one more pair of levels, then
    extra unrestricted pairs. Return the number of initial states for
    that final extension test and its number of survivors.
    """
    if (any(type(v) is not int for v in (ticks, skips, extra))
            or not 0 <= skips < ticks or extra < 0):
        raise ValueError("use nonnegative counts with fewer skips than ticks")

    @lru_cache(maxsize=32768)
    def possible(y, odd=True):
        if len(y) <= 1:
            return True
        if y[1] != (1 if odd else 2*y[0]):
            return False
        return any((odd or x[0] == y[0]) and possible(x, not odd)
                   for x in predecessors(y, int(not odd)))

    def extensions(row, previous):
        upper = 1 if not row or previous else row[-1]+1
        for b in range(upper+1):
            for a in range(1, b+2, 2):
                y = row+(b, a)
                if possible(y):
                    yield y

    def reaches(row, more):
        return not more or any(reaches(y, more-1) for y in extensions(row, False))

    states = [{((), False)}]+[set() for _ in range(skips)]
    counts = []
    for t in range(ticks):
        new = [set() for _ in states]
        for used, group in enumerate(states):
            for row, previous in group:
                for y in extensions(row, previous):
                    following = _advance(y)
                    if used < t and following[-1] < 3:
                        continue
                    if y[-1] == 1 and y[-2] % 2:
                        new[used].add((y, True))
                    if used < skips:
                        for bit in (0, 1):
                            new[used+1].add(((bit,)+following[1:], False))
        states = new
        counts.append(tuple(map(len, states)))
    initial = len(states[-1])
    survivors = sum(any(_advance(y)[-1] >= 3 and reaches(y, extra)
                        for y in extensions(row, previous))
                    for row, previous in states[-1])
    possible.cache_clear()
    return counts, initial, survivors


def high_bound(ticks):
    """Length bound for any interval of ranks >=2, ticks before binary."""
    return ticks-sum(ticks >= t for t in (7, 15, 20, 28))
