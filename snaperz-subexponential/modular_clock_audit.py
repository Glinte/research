"""Exact audit of the canonical one-floor clock obstruction.

All orbit discovery is literal and charged; this is not an accelerator.
"""

from collections import Counter
from fractions import Fraction
import json
from math import floor, ceil
from random import Random

from snaperz import sweep


def head_lap(width):
    if width < 3:
        raise ValueError("the alternating-height theorem requires width >=3")
    root = (width,) + (0,) * (width - 1)
    state, heads = root, []
    while True:
        heads.append(state[0])
        state = sweep(state)
        if state == root:
            return heads


def longest_two_increment_window(values, maximum_samples):
    """Longest contiguous sample window with at most two distinct increments."""
    if not values or maximum_samples < 1:
        raise ValueError("nonempty samples and a positive cap are required")
    differences = [b - a for a, b in zip(values, values[1:])]
    counts, left, best = Counter(), 0, 1
    for right, delta in enumerate(differences):
        counts[delta] += 1
        while len(counts) > 2 or right - left + 2 > maximum_samples:
            old = differences[left]
            counts[old] -= 1
            if counts[old] == 0:
                del counts[old]
            left += 1
        best = max(best, right - left + 2)
    return best


def short_two_floor_head(width, time):
    """Candidate period L+2 law: works at L=3,4; fails at L=5."""
    period = width + 2
    return width - time + 2 * ((time + 2) // period) + width * (time // period)


def audit_width(width):
    heads = head_lap(width)
    period = len(heads)
    reset_targets = [heads[(t + 1) % period] for t, head in enumerate(heads) if head == 1]
    assert len(reset_targets) % 2 == 0
    assert all((a == 2) != (b == 2)
               for a, b in zip(reset_targets, reset_targets[1:] + reset_targets[:1]))
    assert all(2 <= h <= width for h in reset_targets)
    assert all(heads[(t + 1) % period] == head - 1
               for t, head in enumerate(heads) if head >= 2)
    largest = longest_two_increment_window(heads + heads, period)
    assert largest <= width + 2
    # The root-crossing head window attains the necessary head-only bound.
    window = [heads[(period - 2 + j) % period] for j in range(width + 2)]
    assert period >= width + 2
    assert window == [1 + ((1 - j) % width) for j in range(width + 2)]
    assert largest == width + 2
    return {"width": width, "period": period, "literal_sweep_evaluations": period,
            "reset_events": len(reset_targets),
            "reset_height_histogram": dict(sorted(Counter(reset_targets).items())),
            "maximum_two_increment_window_samples": largest,
            "single_floor_chart_count_lower_bound": (period + width + 1) // (width + 2)}


def audit():
    rng = Random(20261106)
    floor_cases = 0
    for _ in range(1000):
        a, b, c, d, e = [Fraction(rng.randrange(-20, 21), rng.randrange(1, 12))
                         for _ in range(5)]
        values = [a * t + b + c * floor(d * t + e) for t in range(-20, 21)]
        allowed = {a + c * floor(d), a + c * ceil(d)}
        assert {y - x for x, y in zip(values, values[1:])} <= allowed
        floor_cases += 1
    records = [audit_width(width) for width in list(range(3, 25)) + [31, 35, 50]]
    for width in (3, 4):
        heads = head_lap(width)
        assert all(short_two_floor_head(width, t) == heads[t % len(heads)]
                   for t in range(10 * len(heads)))
    heads = head_lap(5)
    failure = next(t for t in range(len(heads)) if short_two_floor_head(5, t) != heads[t])
    assert failure == 7
    return {"scope": "one-floor chart obstruction; no new counting algorithm",
            "exact_rational_floor_cases": floor_cases,
            "canonical_laps": records,
            "two_floor_candidate_failure": {
                "width": 5, "time": failure, "predicted_head": short_two_floor_head(5, failure),
                "actual_head": heads[failure], "actual_period": len(heads)},
            "two_floor_scope": "multiple floors are outside the theorem; this one extension fails"}


if __name__ == "__main__":
    print(json.dumps(audit(), indent=2))
