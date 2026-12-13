"""Verify particle walks from independently timed visits to each position."""

from typing import NamedTuple

from local_history_words import Words


U, D, F, J = -1, 1, 0, 2
FAR = 2


class Visit(NamedTuple):
    move: int
    right: int
    after: int
    delay: int = 0


class Walks:
    """A walk starts at zero and consumes the next record at its position."""

    def __init__(self, words):
        self.w = words
        self.cache = {}

    def count(self, x, direction):
        if not x:
            return 0
        key = x, direction
        if key not in self.cache:
            if self.w.children[x]:
                a, b = self.w.children[x]
                result = self.count(a, direction) + self.count(b, direction)
            else:
                result = int(self.w.value[x].move == direction)
            self.cache[key] = result
        return self.cache[key]

    def select(self, x, direction, kth):
        """Length through departure number kth, zero for none, None if short."""
        if not kth:
            return 0
        if self.count(x, direction) < kth:
            return None
        length = 0
        while self.w.children[x]:
            a, b = self.w.children[x]
            left = self.count(a, direction)
            if kth <= left:
                x = a
            else:
                x = b
                kth -= left
                length += self.w.size[a]
        return length+1

    def exits(self, stacks, end, used):
        """Counts for the prefix ending at end after used departures there."""
        w = self.w
        counts = [0]*len(stacks)
        counts[end] = used
        # Every last exit points towards end. On the left of end there
        # is one more rightward crossing than leftward crossing.
        for side in (-1, 1):
            part = w.slice(stacks[end], 0, used)
            j = end+side
            while 0 <= j < len(stacks):
                need = self.count(part, side) + (side < 0)
                k = self.select(stacks[j], -side, need)
                if k is None:
                    return None
                counts[j] = k
                part = w.slice(stacks[j], 0, k)
                j += side
            if self.count(part, side):
                return None
        return counts

    def read(self, stacks, ticks):
        """Return the endpoint and counts, or None if the walk stops early."""
        for end, x in enumerate(stacks):
            low, high = 0, min(ticks, self.w.size[x])
            while low <= high:
                mid = (low+high)//2
                counts = self.exits(stacks, end, mid)
                if counts is None or sum(counts) > ticks:
                    high = mid-1
                elif sum(counts) == ticks:
                    return end, counts
                else:
                    low = mid+1
        return None
