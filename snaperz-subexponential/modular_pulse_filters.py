"""Exact truth-pattern counts for a bounded family of modular pulses.

This does not discover pulse descriptions for canonical Snaperz histories.
No time positions or common-modulus residue table are enumerated.
"""

from dataclasses import dataclass
from math import gcd


@dataclass(frozen=True)
class Pulse:
    modulus: int
    residue: int

    def __post_init__(self):
        if type(self.modulus) is not int or self.modulus < 1 or type(self.residue) is not int:
            raise ValueError("positive integer modulus and integer residue required")
        object.__setattr__(self, "residue", self.residue % self.modulus)

    def at(self, time):
        return int(time % self.modulus == self.residue)


def intersect(left, right):
    """Generalized CRT, including inconsistent/noncoprime congruences."""
    if left is None or right is None:
        return None
    common = gcd(left.modulus, right.modulus)
    difference = right.residue-left.residue
    if difference % common:
        return None
    reduced = right.modulus//common
    step = ((difference//common)*pow(left.modulus//common, -1, reduced)) % reduced if reduced > 1 else 0
    modulus = left.modulus*reduced
    return Pulse(modulus, left.residue+left.modulus*step)


def progression_count(pulse, start, stop):
    if pulse is None:
        return 0
    return ((stop-1-pulse.residue)//pulse.modulus
            -(start-1-pulse.residue)//pulse.modulus)


@dataclass(frozen=True)
class PulsePartition:
    pulses: tuple
    start: int
    stop: int
    intersections: tuple
    counts: tuple
    work: dict

    def count_pattern(self, mask, start=None, stop=None):
        if type(mask) is not int or not 0 <= mask < len(self.counts):
            raise ValueError("pattern mask outside partition")
        start = self.start if start is None else start
        stop = self.stop if stop is None else stop
        if not self.start <= start <= stop <= self.stop:
            raise ValueError("subinterval outside partition")
        self.work["pattern_subinterval_queries"] = self.work.get("pattern_subinterval_queries", 0)+1
        missing = (len(self.counts)-1) ^ mask
        subset, result = missing, 0
        while True:
            self.work["witness_progression_counts"] = self.work.get("witness_progression_counts", 0)+1
            coefficient = -1 if subset.bit_count() & 1 else 1
            result += coefficient*progression_count(self.intersections[mask | subset], start, stop)
            if not subset:
                return result
            subset = (subset-1) & missing

    def first_time(self, mask):
        if type(mask) is not int or not 0 <= mask < len(self.counts):
            raise ValueError("pattern mask outside partition")
        if not self.counts[mask]:
            return None
        lo, hi = self.start, self.stop
        while hi-lo > 1:
            self.work["witness_bisections"] = self.work.get("witness_bisections", 0)+1
            middle = (lo+hi)//2
            if self.count_pattern(mask, lo, middle):
                hi = middle
            else:
                lo = middle
        self.work["witness_times_evaluated"] = self.work.get("witness_times_evaluated", 0)+1
        assert sum(pulse.at(lo) << i for i, pulse in enumerate(self.pulses)) == mask
        return lo

    def summary(self):
        return {"status": "complete", "pulses": [(p.modulus, p.residue) for p in self.pulses],
                "start": self.start, "stop": self.stop, "truth_pattern_counts": self.counts,
                "nonempty_patterns": sum(c > 0 for c in self.counts), "work": self.work}


def partition_pulses(pulses, start, stop, max_patterns=262144):
    if any(type(v) is not int for v in (start, stop, max_patterns)) or start > stop or max_patterns < 1:
        raise ValueError("integer interval and positive pattern budget required")
    pulses = tuple(pulses)
    if any(not isinstance(pulse, Pulse) for pulse in pulses):
        raise ValueError("Pulse instances required")
    # Avoid allocating even the mask-count integer for unreasonable input lists.
    if len(pulses) >= max_patterns.bit_length():
        return {"status": "inconclusive", "reason": "truth_pattern_budget",
                "pulse_count": len(pulses), "max_patterns": max_patterns}
    size = 1 << len(pulses)
    if size > max_patterns:
        return {"status": "inconclusive", "reason": "truth_pattern_budget",
                "pulse_count": len(pulses), "max_patterns": max_patterns}
    intersections, counts = [Pulse(1, 0)], [stop-start]
    for mask in range(1, size):
        bit = mask & -mask
        intersection = intersect(intersections[mask ^ bit], pulses[bit.bit_length()-1])
        intersections.append(intersection)
        counts.append(progression_count(intersection, start, stop))
    subtractions = 0
    for i in range(len(pulses)):
        bit = 1 << i
        for mask in range(size):
            if not mask & bit:
                counts[mask] -= counts[mask | bit]
                subtractions += 1
    assert min(counts) >= 0 and sum(counts) == stop-start
    work = {"CRT_merges": size-1, "progression_counts": size,
            "Mobius_subtractions": subtractions, "time_positions_enumerated": 0}
    return PulsePartition(pulses, start, stop, tuple(intersections), tuple(counts), work)


def check_predicate(partition, predicate):
    """Check a supplied truth-mask predicate at every time; emit an exact witness."""
    if not isinstance(partition, PulsePartition):
        return partition
    checked, failures, first_bad_mask = 0, 0, None
    for mask, count in enumerate(partition.counts):
        if not count:
            continue
        checked += 1
        partition.work["predicate_evaluations"] = partition.work.get("predicate_evaluations", 0)+1
        if not predicate(mask):
            failures += count
            if first_bad_mask is None:
                first_bad_mask = mask
    if first_bad_mask is not None:
        return {"status": "rejected", "failed_times": failures, "checked_patterns": checked,
                "witness_mask": first_bad_mask, "witness_time": partition.first_time(first_bad_mask)}
    return {"status": "accepted_exactly", "checked_patterns": checked, "checked_times": partition.stop-partition.start}
