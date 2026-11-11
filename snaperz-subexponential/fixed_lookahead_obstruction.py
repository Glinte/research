"""Witnesses for the fixed spatial lookahead obstruction.

Reference laps are paid in full. This constructs lower-bound certificates,
not canonical periods without simulation. The all-n theorem's eventual
gcd is not inferred from a finite bank.
"""

from dataclasses import dataclass
from heapq import heappop, heappush
from math import gcd, lcm

from snaperz import sweep


@dataclass(frozen=True)
class ProjectedLoop:
    width: int
    depth: int
    rows: tuple

    @property
    def period(self):
        return len(self.rows)


def projected_cycle(width, depth, max_sweeps=1000000):
    if not (type(depth) is int and type(width) is int and 1 <= depth < width):
        raise ValueError("integer width > depth >= 1 required")
    if type(max_sweeps) is not int or max_sweeps < 1:
        raise ValueError("positive sweep budget required")
    start = state = (1,)*width
    rows = []
    while True:
        if len(rows) == max_sweeps:
            raise RuntimeError("reference sweep budget exhausted; no certificate produced")
        rows.append(state[:depth+1])
        state = sweep(state)
        if state == start:
            return ProjectedLoop(width, depth, tuple(rows))


class PeriodSemigroup:
    """Effective padding for a supplied finite bank, including nonunit gcd."""

    def __init__(self, periods):
        self.periods = tuple(periods)
        if not self.periods or any(type(p) is not int or p < 1 for p in self.periods):
            raise ValueError("nonempty positive integer period bank required")
        self.gcd = gcd(*self.periods)
        reduced = tuple(p//self.gcd for p in self.periods)
        self.minimum_index = min(range(len(reduced)), key=reduced.__getitem__)
        self.modulus = reduced[self.minimum_index]
        distances = [None]*self.modulus
        parents = [None]*self.modulus
        distances[0] = 0
        pending = [(0, 0)]
        while pending:
            distance, residue = heappop(pending)
            if distances[residue] != distance:
                continue
            for index, value in enumerate(reduced):
                target = (residue+value) % self.modulus
                candidate = distance+value
                if distances[target] is None or candidate < distances[target]:
                    distances[target] = candidate
                    parents[target] = residue, index
                    heappush(pending, (candidate, target))
        assert all(distance is not None for distance in distances)
        self.distances, self.parents = tuple(distances), tuple(parents)
        self.threshold = self.gcd*max(distances)

    def decompose(self, length):
        if type(length) is not int or length < 0:
            raise ValueError("nonnegative integer duration required")
        if length % self.gcd:
            return None
        reduced = length//self.gcd
        residue = reduced % self.modulus
        distance = self.distances[residue]
        if reduced < distance:
            return None
        counts = [0]*len(self.periods)
        counts[self.minimum_index] = (reduced-distance)//self.modulus
        while residue:
            residue, index = self.parents[residue]
            counts[index] += 1
        assert sum(p*c for p, c in zip(self.periods, counts)) == length
        return tuple(counts)


def verify_strip(rows, depth, ambient_width=None):
    """Check gates using the independent physical sweep, plus all contacts."""
    rows = tuple(rows)
    if not rows or type(depth) is not int or depth < 1:
        raise ValueError("nonempty strip and positive integer depth required")
    if ambient_width is not None and (type(ambient_width) is not int or ambient_width <= depth):
        raise ValueError("ambient width must exceed the checked depth")
    minima = [None]*depth
    for phase, row in enumerate(rows):
        if len(row) != depth+1 or any(type(x) is not int or x < 0 for x in row):
            raise ValueError("rows must contain depth+1 nonnegative integer occupancies")
        mass = 0
        for index, value in enumerate(row):
            mass += value
            surplus = mass-index-1
            if surplus < 0:
                raise ValueError("negative displayed prefix surplus")
            if index < depth:
                minima[index] = surplus if minima[index] is None else min(minima[index], surplus)
        if ambient_width is not None:
            if mass > ambient_width or (ambient_width == depth+1 and mass != ambient_width):
                raise ValueError("displayed row has no Catalan extension at the ambient width")
        if sweep(row)[:depth] != rows[(phase+1) % len(rows)][:depth]:
            raise ValueError("checked prefix gates disagree across a temporal edge")
    if any(minima):
        raise ValueError("a checked cut has no contact")
    return {"period": len(rows), "depth": depth, "contact_minima": minima,
            "checked_gates": depth*len(rows),
            "maximum_displayed_mass": max(map(sum, rows)),
            "root_head_visits": (None if ambient_width is None else
                                 sum(row[0] == ambient_width for row in rows))}


def strip_frontiers(rows, depth):
    """Extract the first depth contact frontiers from a verified strip."""
    period = len(rows)
    incoming = (0,)*period
    frontiers = []
    for cut in range(1, depth+1):
        masses = tuple(sum(row[:cut]) for row in rows)
        outgoing = tuple(masses[t]-masses[(t+1) % period] for t in range(period))
        required = tuple(-outgoing[t] if rows[t][cut-1]+incoming[t] == 1 else -1
                         for t in range(period))
        frontiers.append((outgoing, required))
        incoming = outgoing
    return tuple(frontiers)


@dataclass(frozen=True)
class RootedFamily:
    reference: ProjectedLoop
    bank: tuple
    block_indices: tuple
    block_length: int
    choices: int
    padding_counts: tuple
    gcd: int
    padding_threshold: int

    def summary(self):
        return {"ambient_width": self.reference.width, "depth": self.reference.depth,
                "canonical_period": self.reference.period,
                "supplied_period": 2*self.reference.period,
                "bank_widths": [loop.width for loop in self.bank],
                "bank_periods": [loop.period for loop in self.bank],
                "bank_gcd": self.gcd, "padding_threshold": self.padding_threshold,
                "block_length": self.block_length, "independent_choices": self.choices,
                "distinct_rooted_profiles": 1 << self.choices,
                "padding_counts": self.padding_counts,
                "paid_reference_sweeps": self.reference.period+sum(loop.period for loop in self.bank),
                "paid_reference_gates": self.reference.period*(self.reference.width-1)
                    +sum(loop.period*(loop.width-1) for loop in self.bank)}


def rooted_family(depth, width, bank_widths, block_widths=None, max_sweeps=1000000):
    bank_widths = tuple(sorted(set(bank_widths)))
    if not bank_widths or width <= max(bank_widths):
        raise ValueError("ambient width must exceed every supplied bank width")
    block_widths = (depth+1, depth+2) if block_widths is None else tuple(block_widths)
    if len(block_widths) != 2 or len(set(block_widths)) != 2 or not set(block_widths) <= set(bank_widths):
        raise ValueError("two distinct block widths from the bank required")
    bank = tuple(projected_cycle(m, depth, max_sweeps) for m in bank_widths)
    reference = projected_cycle(width, depth, max_sweeps)
    indices = tuple(bank_widths.index(m) for m in block_widths)
    length = lcm(*(bank[index].period for index in indices))
    padding = PeriodSemigroup(loop.period for loop in bank)
    if reference.period % padding.gcd or reference.period < padding.threshold:
        raise ValueError("the supplied bank does not certify padding for this reference period")
    choices = (reference.period-padding.threshold)//length
    remainder = reference.period-choices*length
    counts = padding.decompose(remainder)
    assert counts is not None
    return RootedFamily(reference, bank, indices, length, choices, counts,
                        padding.gcd, padding.threshold)


def rooted_witness(family, bits):
    bits = tuple(bits)
    if len(bits) != family.choices or any(type(bit) is not int or bit not in (0, 1) for bit in bits):
        raise ValueError("one binary choice per equal-length block required")
    rows = list(family.reference.rows)
    for bit in bits:
        loop = family.bank[family.block_indices[bit]]
        rows.extend(loop.rows*(family.block_length//loop.period))
    for loop, count in zip(family.bank, family.padding_counts):
        rows.extend(loop.rows*count)
    assert len(rows) == 2*family.reference.period
    root_phase = next(t for t, row in enumerate(rows) if row[0] == family.reference.width)
    return tuple(rows[root_phase:]+rows[:root_phase])
