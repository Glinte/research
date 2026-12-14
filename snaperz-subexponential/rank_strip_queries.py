"""Packed counting by prefix covers and height-clipped strip powers."""

from bisect import bisect_right
from dataclasses import dataclass
from itertools import pairwise
from typing import NamedTuple

from rank_cover import contacts, step
from rank_gap_word import first, previous


class Arc(NamedTuple):
    ticks: int
    end: tuple


class Powers:
    """One exact backend, retaining only powers actually traversed."""

    def __init__(self):
        self.table = {}
        self.calls = 0

    def _jump(self, x, height, k):
        key = x, height, k
        if key not in self.table:
            if k == 0:
                arc = Arc(1, step(x))
            else:
                arc = self._jump(x, height, k - 1)
                if arc.end[-1] < height:
                    more = self._jump(arc.end, height, k - 1)
                    arc = Arc(arc.ticks + more.ticks, more.end)
            self.table[key] = arc
        return self.table[key]

    def advance(self, x, ticks, height):
        """Stop at the first positive-time hit of height, or after ticks."""
        self.calls += 1
        assert x[-1] < height and ticks >= 0
        if len(x) == 1:
            return Arc(ticks, x)
        # A Catalan last position can never reach the width.
        height = min(height, len(x))
        used = 0
        for k in reversed(range(ticks.bit_length())):
            if ticks >> k & 1:
                arc = self._jump(x, height, k)
                used += arc.ticks
                x = arc.end
                if x[-1] >= height:
                    break
        return Arc(used, x)


def _translated(backend, row, ticks, height):
    if not ticks:
        return Arc(0, row)
    base = row[0]
    x = tuple(p - base for p in row)
    arc = backend.advance(x, ticks, height - base)
    return Arc(arc.ticks, tuple(p + base for p in arc.end))


def suffix(backend, row, limit, goal):
    """Return a clipped suffix arc and its contacts, including the input.

    The left exterior stays free through limit. The last position starts
    strictly below goal. No contact information is needed from the backend.
    """
    assert row[-1] < goal
    seen = contacts(row)
    ticks = 0
    while ticks < limit:
        boundaries = [0]
        boundaries.extend(i for i in range(1, len(row)) if not (seen >> i & 1))
        boundaries.append(len(row))
        pieces = list(pairwise(boundaries))
        # Probe from the left. Never probe through another piece's
        # possible contact on its left.
        earliest = limit - ticks + 1
        probes = []
        for a, b in pieces:
            threshold = row[b] - 1 if b < len(row) else goal
            arc = _translated(backend, row[a:b], earliest - 1, threshold)
            probes.append(arc)
            if arc.end[-1] >= threshold:
                earliest = arc.ticks
        # Read all pieces at the last tick before the first merge.
        before = []
        for (a, b), arc in zip(pieces, probes, strict=True):
            if arc.ticks != earliest - 1:
                arc = _translated(backend, row[a:b], earliest - 1, goal)
            before.extend(arc.end)
        ticks += earliest - 1
        row = tuple(before)
        if ticks == limit:
            break
        row = step(row)
        ticks += 1
        old = seen
        seen |= contacts(row)
        if row[-1] >= goal:
            break
        assert old != seen
    return Arc(ticks, row), seen


@dataclass
class Branch:
    start: int
    row: tuple
    left: "Hit"


@dataclass
class Cover:
    initial: tuple
    ticks: int
    end: tuple
    branches: list[Branch]


class Hit:
    """A chain of covers ending at one goal, with doubling pointers."""

    def __init__(self, cover, after=None):
        self.cover = cover
        self.jumps = []
        self.end = cover.end
        self.ticks = cover.ticks
        if after is not None:
            self.ticks += after.ticks
            self.end = after.end
            self.jumps.append(after)
            k = 0
            while len(self.jumps[k].jumps) > k:
                self.jumps.append(self.jumps[k].jumps[k])
                k += 1


class StripCounter:
    """One table for a packed lap. A backend may implement just advance."""

    def __init__(self, backend=None):
        self.backend = backend if backend is not None else Powers()
        self.covers = {}
        self.hits = {}
        self.starts = []
        self.roots = []
        self.period = 0

    def _seek_hit(self, hit, ticks):
        remaining = hit.ticks - ticks
        for k in reversed(range(len(hit.jumps))):
            if k < len(hit.jumps) and hit.jumps[k].ticks >= remaining:
                hit = hit.jumps[k]
        return self._seek_cover(hit.cover, hit.ticks - remaining)

    def _seek_cover(self, cover, ticks):
        if ticks == 0:
            return cover.initial
        if ticks == cover.ticks:
            return cover.end
        branch = next(b for b in reversed(cover.branches) if b.start <= ticks)
        age = ticks - branch.start
        if not age:
            return branch.row
        left = self._seek_hit(branch.left, age)
        # This segment is already certified. No outer cutoff is needed.
        right, _ = suffix(self.backend, branch.row[len(left):], age, len(branch.row))
        return left + right.end

    def _hit(self, x, goal):
        """Return the prefix up to its closing advance."""
        pending = []
        while (x, goal) not in self.hits:
            link = self._cover(x, goal)
            if link.end[-1] >= goal:
                self.hits[x, goal] = Hit(link)
                break
            pending.append(link)
            x = link.end
        result = self.hits[x, goal]
        for link in reversed(pending):
            result = Hit(link, result)
            self.hits[link.initial, goal] = result
        return result

    def _cover(self, x, goal):
        key = x, goal
        if key in self.covers:
            return self.covers[key]
        row = step(x)
        seen = contacts(row)
        ticks = 1
        branches = []
        while row[-1] < goal:
            left = first(row, seen)
            c = len(left)
            if c == len(row):
                break
            hit = self._hit(left, row[c] - 1)
            branches.append(Branch(ticks, row, hit))
            right, mask = suffix(self.backend, row[c:], hit.ticks - 1, goal)
            if right.end[-1] >= goal:
                row = self._seek_hit(hit, right.ticks) + right.end
                ticks += right.ticks
                break
            # The hitting advance is unblocked. Its inverse gives the
            # prefix immediately before the actual joint sweep.
            row = step(previous(hit.end) + right.end)
            ticks += hit.ticks
            seen |= mask << c
            seen |= contacts(row)
            assert seen >> c & 1
        result = Cover(x, ticks, row, branches)
        self.covers[key] = result
        return result

    def read(self, ticks):
        """Random access on the represented lap, including the packed seam."""
        if not self.roots or not 0 <= ticks <= self.period:
            raise ValueError("output outside a represented lap")
        i = bisect_right(self.starts, ticks) - 1
        return self._seek_cover(self.roots[i], ticks - self.starts[i])

    def packed(self, n):
        if type(n) is not int or n < 1:
            raise ValueError("positive width required")
        self.starts = []
        self.roots = []
        self.period = 0
        root = x = (0,) * n
        while True:
            link = self._cover(x, n)
            self.starts.append(self.period)
            self.roots.append(link)
            self.period += link.ticks
            x = link.end
            if x == root:
                break
        epsilon = int(self.period % 2 == 0 and self.read(self.period // 2)[-1] == n - 1)
        return {"period": self.period, "epsilon": epsilon,
                "pulses": (1 + epsilon) * self.period - n + 1}
