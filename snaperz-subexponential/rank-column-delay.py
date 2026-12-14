"""Verify the bounded delay and its one-mask test on inverse cycles."""

from collections import Counter
from typing import NamedTuple

from snaperz import states, sweep


def lap(root):
    rows = [root]
    current = sweep(root)
    while current != root:
        rows.append(current)
        current = sweep(current)
    return rows[:1] + rows[:0:-1]


class Run(NamedTuple):
    start: int
    gap: int
    length: int
    absence: int
    pile: int

    @property
    def total(self):
        return self.pile + self.absence

    @property
    def eligible(self):
        return self.length >= 3 and self.absence <= 1 and self.total >= 2


def runs(rows, j):
    p = len(rows)
    for t, row in enumerate(rows):
        if not row[j] or rows[t-1][j]:
            continue
        z = 1
        while not rows[(t-z-1) % p][j]:
            z += 1
        length = 1
        while rows[(t+length) % p][j]:
            length += 1
        a = 0
        while a < length and not rows[(t+a) % p][j-1]:
            a += 1
        assert a < length
        yield Run(t, z, length, a, row[j])


def mask_records(rows, j):
    """Extract cyclic gap and hit lengths directly from the incoming mask."""
    mask = [bool(x[j-1] and x[j]) for x in rows]
    p = len(rows)
    for t, hit in enumerate(mask):
        if hit and not mask[t-1]:
            gap = length = 1
            while not mask[(t-gap-1) % p]:
                gap += 1
            while mask[(t+length) % p]:
                length += 1
            yield gap, length


def verify(rows, j, block, counts):
    """Use only the initial right bits along the diagonal to pick d."""
    n = len(rows[0])
    r = len(block)
    d = 0
    while d+1 < r and rows[(block[d].start-d) % len(rows)][j+d+1]:
        d += 1
    assert d <= n-j-2 and 5*d <= 4*(n-j)
    if all(x.total >= 3 for x in block):
        assert 2*d <= n-j
    if any(x.absence == 0 for x in block):
        assert d or r == 1
    m = block[0].length
    for i, x in enumerate(block[:d]):
        if x.length != m or x.total < m:
            break
        assert (m-1)*(i+1) <= n-j
    for x, y in zip(block, block[d+1:]):
        assert x.total >= 3 and (x.total == 3) == (y.length == 3)
        counts["comparisons"] += 1
        counts["matches"] += int(x.total == 3)
        counts["delayed_matches"] += int(d > 0 and x.total == 3)
    counts["max_delay"] = max(counts["max_delay"], d)
    counts["max_block"] = max(counts["max_block"], r)
    return d


def check(rows, counts, packed=False):
    n = len(rows[0])
    counts["cycles"] += 1
    counts["rows"] += len(rows)
    for j in range(1, n):
        seq = list(runs(rows, j))
        size = len(seq)
        if packed:
            mask = list(mask_records(rows, j))
            assert len(mask) == size
            marks = [gap+b == 4 for gap, b in mask]
            for i, (gap, b) in enumerate(mask):
                x = seq[i]
                assert x.pile == mask[-1-i][1]
                assert (gap, b) == (x.gap+x.absence, x.length-x.absence)
                assert (gap <= 2 and b+gap >= 4 and mask[-1-i][1]+gap >= 3) == (
                    x.gap == 1 and x.eligible)
        for i, x in enumerate(seq):
            if not x.eligible:
                continue
            block = [x]
            # Try every start. On a wholly eligible cycle allow an extra
            # n runs so even the longest delay leaves a full cycle to test.
            for k in range(i+1, i+size+n):
                y = seq[k % size]
                if y.gap != 1 or not y.eligible:
                    break
                block.append(y)
            d = verify(rows, j, block, counts)
            if packed and x.gap == 1:
                for k in range(i, i+len(block)-d-1):
                    assert marks[(-1-k) % size] == marks[(k+d+1) % size]
                    counts["mask_checks"] += 1


if __name__ == "__main__":
    small = Counter()
    for width in range(1, 11):
        seen = set()
        for root in states(width):
            if root not in seen:
                cycle = lap(root)
                seen.update(cycle)
                check(cycle, small)
    print("All cycles through 10", dict(small))
    packed = Counter()
    for width in range(1, 31):
        check(lap((width,) + (0,)*(width-1)), packed, packed=True)
    print("Packed laps through 30", dict(packed))
