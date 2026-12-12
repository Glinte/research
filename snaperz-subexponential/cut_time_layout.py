"""Erodible identity minors in arbitrary layouts of whole Snaperz cells."""

from collections import defaultdict
from dataclasses import dataclass

from cut_time_freeze import CRITICAL, NATIVE, Code, evolve


@dataclass(frozen=True)
class Pattern:
    code: Code
    phase: int
    sites: tuple
    bits: int = 1

    @property
    def modulus(self):
        return self.code.width - self.code.pitch * len(self.code.rows)

    def locate(self, left, right):
        """Map desired first sites to a common family and group number."""
        d = self.code.pitch
        distance = right - left + self.sites[0]
        if distance % d:
            raise ValueError("incompatible residues")
        q = -(distance // d) % (self.modulus // d)
        h = (distance + d * q) // self.modulus
        b = right + d * len(self.code.rows) * h
        return Family(self, q, b), h


PATTERNS = (
    Pattern(CRITICAL, 0, (0, 3)),
    Pattern(CRITICAL, 1, (1, 4)),
    Pattern(CRITICAL, 2, (2, 3)),
    Pattern(CRITICAL, 3, (2, 4)),
    Pattern(CRITICAL, 4, (3, 4)),
    Pattern(CRITICAL, 9, (3, 7)),
    Pattern(CRITICAL, 0, (0, 3, 6, 9), 2),
    Pattern(NATIVE, 1, (1, 5)),
    Pattern(NATIVE, 3, (3, 5)),
    Pattern(NATIVE, 5, (4, 5)),
    Pattern(NATIVE, 6, (4, 6)),
    Pattern(NATIVE, 9, (4, 8)),
    Pattern(NATIVE, 13, (4, 9)),
)


@dataclass(frozen=True)
class Family:
    pattern: Pattern
    shifts: int
    boundary: int

    @property
    def phase(self):
        code = self.pattern.code
        return self.pattern.phase + self.shifts * (code.steps + code.pitch)

    def source(self, h):
        code = self.pattern.code
        u = self.boundary - code.width * h + code.pitch * self.shifts
        return tuple(u + c for c in self.pattern.sites)

    def target(self, h):
        code = self.pattern.code
        j = self.boundary - code.pitch * len(code.rows) * h
        return j, j + code.pitch * self.pattern.bits

    def witness(self, n, k, signature, section=18):
        """Construct (x, I^k x) for a {group: bit} signature.

        Group one is the rightmost full code group. The optional guard of
        k+1 terminal ones is always included, so k is also an event time.
        """
        code = self.pattern.code
        b = self.boundary
        a = section + (b - section) % code.width
        g = len(code.rows)
        end = n - k - 1
        t = self.phase + k
        if section < 18 or k <= 0 or a >= b or b >= end:
            raise ValueError("wrong section, gap or boundary")
        message = [0] * (g * ((b - a) // code.width))
        for h, z in signature.items():
            u = b - code.width * h
            if (
                z not in (0, 1)
                or h <= 0
                or g * h <= self.pattern.bits
                or u < a + 2 * t
                or u + code.width + 2 * t > end
                or u + 12 + 2 * self.phase > b
                or code.steps * (g * h + 1) > t
            ):
                raise ValueError("invalid signature or insufficient padding")
            start = len(message) - g * h
            message[start : start + self.pattern.bits] = [z] * self.pattern.bits
        raw = (a,) + (0,) * (a - 1) + code.encode(message) + (1,) * (end - b)
        x = evolve(raw, self.phase) + (1,) * (k + 1)
        return x, evolve(x, k)


def windows(m, k, section=18):
    """Fixed source and destination windows and sufficient physical width."""
    if section < 18 or m < 128 or k < 24 * m:
        raise ValueError("use section >= 18, m >= 128 and k >= 24m")
    first = section + 2 * k + 300
    return (
        range(first, first + m),
        range(first + 2 * m, first + 3 * m),
        section + 6 * k + 700,
    )


def best(left, right, source_side, target_side):
    """Find a largest certified family separated by the specified cut.

    left, right are the two windows. source_side and target_side give the
    respective sets of variables on one side of the cut.
    """
    winner, groups = None, ()
    for p in PATTERNS:
        d = p.code.pitch
        for inside in (False, True):
            starts = [
                i
                for i in left
                if all(
                    (l := i + c - p.sites[0]) in left and (l in source_side) == inside
                    for c in p.sites
                )
            ]
            targets = [
                j
                for j in right
                if all(
                    u in right and (u in target_side) != inside
                    for u in (j, j + d * p.bits)
                )
            ]
            found = defaultdict(list)
            for i in starts:
                for j in targets:
                    if (j - i + p.sites[0]) % d == 0:
                        family, h = p.locate(i, j)
                        found[family].append(h)
            for family, candidate in found.items():
                if len(candidate) > len(groups):
                    winner, groups = family, tuple(candidate)
    return winner, groups
