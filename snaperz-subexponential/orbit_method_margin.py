"""Sharp examples for the two-clock margin on unrestricted erodible rows."""

from functools import lru_cache

from arithmetic_return_family import inverse_sweep

START = (1, 2, 2, 1, 2, 2, 2, 1, 2)
SHORT = (2, 2, 1, 2)
LONG = (2, 4, 2, 1, 2, 2, 1, 2)


def blocks(width, index=0):
    """Prepends in construction order for a row of width >= 2."""
    if type(width) is not int or width < 2:
        raise ValueError("integer width at least two required")
    if type(index) is not int or index < 0:
        raise ValueError("nonnegative index required")
    result = []
    left = width - 2
    if left >= sum(START):
        result.extend(START)
        left -= sum(START)
        counts = _counts(left)
        if index >= counts[-1]:
            raise ValueError("index outside family")
        while left >= sum(LONG):
            before = counts[left-sum(SHORT)]
            if index < before:
                word = SHORT
            else:
                index -= before
                word = LONG
            result.extend(word)
            left -= sum(word)
    elif index:
        raise ValueError("index outside family")

    while left:
        k = len(result)
        a = START[k] if k < len(START) else SHORT[(k-len(START)) % len(SHORT)]
        a = min(left, a)
        result.append(a)
        left -= a
    return tuple(result)


def _counts(left):
    ways = [1] * (left+1)
    for t in range(sum(LONG), left+1):
        ways[t] = ways[t-sum(SHORT)] + ways[t-sum(LONG)]
    return ways


def count(width):
    """Number in this certified subfamily, indexed by the earlier width."""
    if type(width) is not int or width < 2:
        raise ValueError("integer width at least two required")
    return _counts(max(0, width-2-sum(START)))[-1]


def row(word, start=(2, 0)):
    """Prepend D^a Z^a to the deletion record of a Catalan start at each step."""
    x = tuple(start)
    for a in word:
        if type(a) is not int or a < 1:
            raise ValueError("positive block sizes required")
        for _ in range(a):
            if x[-1]:
                raise ValueError("illegal idle preimage")
            x = inverse_sweep(x)
        for _ in range(a):
            x = inverse_sweep(x + (1,))
    return x


def sharp_pair(n):
    """Return u and u || 1 minimizing H(u)+H(u || 1)-4(n-1) at positive marginal."""
    if type(n) is not int or n < 1:
        raise ValueError("positive integer width required")
    x = (1,)*(n-1) if n in (1, 2, 4) else row(blocks(n-1))
    return x, x + (1,)


SECTION_START = (2, 0, 4, 0, 0, 1, 1, 0, 2, 0, 2, 0, 2, 1, 1, 0)
SECTION_WORD = (2, 1, 2, 2, 1, 2)


def section_pair(n, index=0):
    """Positive marginal exactly 467 on the sixteen-cell suspension."""
    if type(n) is not int or n < 27:
        raise ValueError("integer width at least 27 required")
    suffix = blocks(n-10, index)[len(START):]
    x = row(SECTION_WORD + suffix, SECTION_START)
    return x, x + (1,)


class SuffixCheck:
    """Overapproximate arbitrary left contexts on a fixed terminal window."""

    def __init__(self, width):
        if type(width) is not int or width < 1:
            raise ValueError("positive window width required")
        self.width = width
        self.step = lru_cache(None)(self._step)

    def _step(self, x, drop):
        if not drop and x[-1]:
            return None
        y = inverse_sweep(x + (1,)*drop)
        if len(y) > self.width:
            return (y[-self.width:],)
        # One more inverse gate on the left can change only y[0].
        choices = (y[0], y[0]-1) if y[0] else range(len(y)-sum(y)+1)
        return tuple((a,) + y[1:] for a in choices)

    def advance(self, states, word):
        for a in word:
            for t in range(2*a):
                new = set()
                for x in states:
                    results = self.step(x, t >= a)
                    if results is None:
                        return None
                    new.update(results)
                states = new
        return frozenset(states)

    def closure(self, initial, loops):
        if len(initial) < self.width:
            raise ValueError("initial row shorter than the window")
        seen = set()
        todo = {initial[-self.width:]}
        while todo:
            seen.update(todo)
            new = set()
            for word in loops:
                following = self.advance(todo, word)
                if following is None:
                    return None
                new.update(following)
            todo = new - seen
        return frozenset(seen)


def certificate():
    return SuffixCheck(14).closure(row(START), [SHORT, LONG])


if __name__ == "__main__":
    print(len(certificate()))
