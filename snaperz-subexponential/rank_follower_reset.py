"""What a straight valley reveals about the following ranks.

Inputs are literal positions of one particle. See rank-follower-reset.md.
"""

from typing import NamedTuple


class Valley(NamedTuple):
    start: int
    bottom: int
    count: int

    @property
    def end(self):
        return self.bottom+self.count


def descents(y):
    """Maximal straight descent, flat bottom and first step back up."""
    t = 1
    while t < len(y):
        if y[t] >= y[t-1]:
            t += 1
            continue
        start = t-1
        while t+1 < len(y) and y[t+1] < y[t]:
            t += 1
        bottom = t
        while t+1 < len(y) and y[t+1] == y[t]:
            t += 1
        if t+1 < len(y) and y[t+1] > y[t]:
            yield Valley(start, bottom, t-bottom+1)
        t += 1


class Strip(NamedTuple):
    known: tuple
    floor: int  # lower bound on the next position, with absent ranks at infinity

    def advance(self, head):
        """Apply one sweep, losing a rank only at an undecided exterior tie."""
        new = []
        left = head
        for j, old in enumerate(self.known):
            if old < left:
                raise ValueError("crossing")
            if old == left:
                if j+1 < len(self.known):
                    left += self.known[j+1] > old
                elif self.floor > old:
                    left += 1
                else:
                    return Strip(tuple(new), old)
            elif old > left+1:
                left = old
            new.append(left)
        floor = self.floor if self.floor > left+1 else left
        return Strip(tuple(new), floor)

    def split(self, head):
        """Return None when the next position could be tied or separated."""
        if self.known:
            return self.known[0] > head
        return True if self.floor > head else None


def initialize(g, h, count):
    """Endpoint of a straight valley from g to h with count bottom visits."""
    depth = g-h
    if depth < 1 or count < 1:
        raise ValueError("expected a lower endpoint and a positive bottom count")
    width = min(depth, count-1)
    return Strip(tuple(range(h+1, h+width+1)), g + (depth >= count))


def read(y, valley):
    """Emit every determined right split starting at a valley's first rise."""
    t = valley.end
    strip = initialize(y[valley.start], y[t], valley.count)
    while True:
        bit = strip.split(y[t])
        if bit is None:
            return
        yield t, bit
        t += 1
        if t == len(y):
            return
        strip = strip.advance(y[t])


def approach(y, t, direction):
    """Look outward from a plateau end on a cyclic path without duplicate root.

    Return (net drop, bottom visits) or None. Use -1 at the first
    plateau visit and +1 at its last visit.
    """
    if direction not in (-1, 1):
        raise ValueError("the reading direction must be +1 or -1")
    p = len(y)
    h = y[t % p]
    if y[(t+direction) % p] >= h:
        return None
    while y[(t+direction) % p] < y[t % p]:
        t += direction
    count = 1
    while y[(t+direction) % p] == y[t % p]:
        t += direction
        count += 1
    while y[(t+direction) % p] > y[t % p]:
        t += direction
    drop = y[t % p]-h
    return (drop, count) if drop > 0 else None


def canonical(drop, count, limit):
    """Guaranteed input split bits from one end, capped at limit.

    This literal check stops at the proven erasure horizon and does
    not assume an erasure-time bound.
    """
    from eroding_prefix import erase_step
    from snaperz import sweep

    if min(drop, count) < 1 or limit < 0:
        raise ValueError("positive drop and count and nonnegative limit required")
    if drop < count and drop == 1:
        return bytes((1, 0))[:limit]
    row = (1,)*min(drop, count)
    prefix = row
    bits = bytearray()
    for _ in range(limit):
        bits.append(row[0] == 1)
        if not prefix:
            break
        if drop < count:
            prefix = erase_step(prefix)
        row = sweep(row)
    return bytes(bits)


def census(paths):
    """Collect predictions on free stays. Skip fixed and even native ranks."""
    n = len(paths)
    starts = protected = free = covered = longest = 0
    for i in range(2, n):
        if n % 2 == i % 2 == 0:
            continue
        x, y = paths[i-1], paths[i]
        seen = bytearray(len(y))
        for valley in descents(y):
            depth = y[valley.start]-y[valley.end]
            if depth <= 0:
                continue
            starts += 1
            protected += depth >= valley.count
            for t, bit in read(y, valley):
                if bit != (paths[i+1][t] > y[t]):
                    raise ValueError("incorrect split prediction")
                seen[t] = 1
            longest = max(longest, t-valley.end+1)
        for t in range(1, len(y)):
            if y[t] == y[t-1] and x[t] < y[t]:
                free += 1
                covered += seen[t-1]
    return starts, protected, free, covered, longest


if __name__ == "__main__":
    import argparse
    from pruned_forest import positions

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("width", nargs="+", type=int)
    print("n starts protected free covered longest")
    for n in parser.parse_args().width:
        print(n, *census(positions(n)), flush=True)
