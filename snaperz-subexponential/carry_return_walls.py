"""Reassemble the two Dyck orders from permutations at fixed wall heights."""

from dataclasses import dataclass


@dataclass(frozen=True)
class Assembly:
    """One index per lexical D. A tip has a nonempty U run."""

    runs: tuple
    stays: tuple
    walls: tuple
    heights: tuple
    degrees: tuple
    successor: tuple
    duration: tuple
    rotation: tuple
    tips: tuple

    def head(self, i, side):
        """One-particle head permutation, without the elapsed time."""
        side ^= self.stays[i] % 2
        if side:
            i = self.rotation[i]
        side ^= int(self.runs[i] > 0)
        return (self.walls[i] if side else self.successor[i]), side

    def advance(self, i):
        """The induced permutation G when the waits all vanish."""
        return self.walls[self.tips[self.rotation[i]]]

    def wall_duration(self, i, *, native=False):
        """Elapsed sweeps from entry i to the next entry at its fixed wall."""
        return (self.stays[i] + (2 if native else 1)*self.degrees[i]
                + self.duration[self.walls[i]])


def assemble(runs, walls, stays=None):
    """Invert the matching on a primitive lexical Dyck word with optional waits."""
    runs, walls = tuple(runs), tuple(walls)
    n = len(runs)
    stays = (0,)*n if stays is None else tuple(stays)
    if not n or len(walls) != n or len(stays) != n:
        raise ValueError("nonempty arrays of equal length required")

    # Last-child chains end at tips. Close each chain into a cycle.
    chain = [None]*n
    levels = []
    heights = []
    degrees = [0]*n
    stack = []
    for i, s in enumerate(runs):
        if not stack and i:
            raise ValueError("multiple lexical roots")
        if stack:
            degrees[stack[-1]] += 1
        if len(stack) == len(levels):
            levels.append([])
        levels[len(stack)].append(i)
        stack.append(i)
        heights.append(len(stack))
        if not 0 <= s <= len(stack) or stays[i] < 0:
            raise ValueError("invalid run or wait")
        if s:
            child = stack.pop()
            for _ in range(s-1):
                j = stack.pop()
                chain[j] = child
                child = j
            chain[i] = child
    if stack:
        raise ValueError("incomplete lexical word")
    seen = [False]*n
    for i, j in enumerate(walls):
        if not 0 <= j < n or seen[j] or heights[i] != heights[j]:
            raise ValueError("need a permutation at each height")
        seen[j] = True

    rotation = [None]*n
    for i, j in enumerate(chain):
        rotation[j-1] = i

    # Splice disjoint intervals of the current level into the next level.
    successor = [None]*n
    duration = [2]*n
    for level in levels:
        for i in level:
            target = walls[chain[i]]
            if runs[i]:
                successor[i] = target
                continue
            j = walls[i]
            while True:
                duration[target] += duration[j]+stays[j]
                if not runs[j]:
                    break
                j = walls[j]
            successor[j] = target

    tips = list(range(n))
    for i, s in enumerate(runs):
        if s:
            j = successor[i]
            while not runs[j]:
                j = successor[j]
            tips[i] = j
    return Assembly(runs, stays, walls, tuple(heights), tuple(degrees),
                    tuple(successor), tuple(duration), tuple(rotation), tuple(tips))
