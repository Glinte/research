"""One-particle growth of the two Dyck orders, with arbitrary terminal stays."""

from dataclasses import dataclass

from terminal_recursion_dyck import paired_orders


@dataclass(frozen=True)
class Leaves:
    """Full stopped-basin leaves in the lexical order of the contracted tree."""

    runs: tuple
    stays: tuple
    successor: tuple

    def growth(self):
        return Growth(self.runs, self.stays,
                      *paired_orders(self.runs, self.successor, self.stays))


@dataclass(frozen=True)
class Growth:
    runs: tuple
    stays: tuple
    heights: tuple
    following: tuple
    match: tuple
    duration: tuple

    def exit(self, i, side):
        """The two successors leaving the children of i, numbered from the end."""
        letter = self.following[i if side else ~i]
        return (~letter, 0) if letter < 0 else (self.match[letter], 1)

    def grow(self):
        """Replace i by stays[i]+2 children and fill their time successors."""
        runs = []
        stays = []
        base = []
        for s, g, d in zip(self.runs, self.stays, self.duration):
            base.append(len(runs))
            runs.extend([0]+[1]*g+[1+s])
            stays.extend([0, d-1]+[0]*g)
        successor = list(range(2, len(runs)+2))
        for i, first in enumerate(base):
            for side in (0, 1):
                j, head = self.exit(i, side)
                successor[first+self.stays[i]+side] = base[j]+head
        return Leaves(tuple(runs), tuple(stays), tuple(successor))

    def advance(self, i, head):
        """Next head, elapsed sweeps and visits at one mass higher."""
        g, s, d = self.stays[i], self.runs[i], self.duration[i]
        side = (g+head) % 2
        duration = g+1+side*(1+s)+head*(d-1)
        visits = 0
        if self.heights[i] == self.heights[-1]:
            visits = (g+side-head)//2+head*d
        return self.exit(i, side), duration, visits

    def packed(self):
        """Packed period and terminal visits one particle higher."""
        last = len(self.runs)-1
        start = (last, (self.stays[last]+1) % 2)
        state = start
        period = visits = 0
        while True:
            state, a, b = self.advance(*state)
            period += a
            visits += b
            if state == start:
                return period, visits


def tree(r):
    if type(r) is not int or r < 2:
        raise ValueError("mass at least two required")
    result = Leaves((1,), (0,), (0,))
    for _ in range(2, r):
        result = result.growth().grow()
    return result


def count(n):
    if type(n) is not int or n < 2:
        raise ValueError("width at least two required")
    return (2, 1) if n == 2 else tree(n-1).growth().packed()
