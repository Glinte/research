"""Non-orbit-based Catalan orders and exhaustive interval diagnostics.

Ranking is polynomial in the state length. ``screen`` explicitly enumerates
the full Catalan domain; it is a falsification experiment, not a fast counter.
All ranks are zero based.
"""

import argparse
import csv
from functools import cache
import sys

from snaperz import catalan_number, height, states, sweep


@cache
def completions(slots, remaining, final_height=None):
    """Number of legal suffixes, optionally with a specified final descent.

    Prefix slack is slots-remaining. A positive coordinate with exactly h
    slots left is the last positive coordinate precisely when height is h.
    """
    if slots == 0:
        return int(remaining == 0)
    if not 0 <= remaining <= slots or (
        final_height is not None and final_height > slots and remaining
    ):
        return 0
    low = max(0, remaining - slots + 1)
    high = remaining
    if final_height is not None:
        if slots < final_height:
            high = 0
        elif slots == final_height:
            low = max(low, 1)
    return sum(completions(slots - 1, remaining - a, final_height)
               for a in range(low, high + 1))


def rank(state, *, by_height=False):
    n = len(state)
    if n < 1 or any(a < 0 for a in state) or sum(state) != n:
        raise ValueError("expected a nonempty Catalan state")
    target = height(state) if by_height else None
    result = sum(completions(n, n, h) for h in range(1, target or 1))
    remaining = n
    for i, actual in enumerate(state):
        slots = n - i
        low = max(0, remaining - slots + 1)
        if not low <= actual <= remaining:
            raise ValueError("Catalan prefix constraint violated")
        for a in range(low, actual):
            if target is not None and ((slots < target and a) or
                                       (slots == target and a == 0)):
                continue
            result += completions(slots - 1, remaining - a, target)
        remaining -= actual
    return result


def unrank(n, index, *, by_height=False):
    if n < 1 or not 0 <= index < catalan_number(n):
        raise ValueError("rank outside the nonempty Catalan domain")
    target = None
    if by_height:
        for h in range(1, n + 1):
            size = completions(n, n, h)
            if index < size:
                target = h
                break
            index -= size
    remaining = n
    result = []
    for slots in range(n, 0, -1):
        for a in range(max(0, remaining - slots + 1), remaining + 1):
            if target is not None and ((slots < target and a) or
                                       (slots == target and a == 0)):
                continue
            size = completions(slots - 1, remaining - a, target)
            if index < size:
                result.append(a)
                remaining -= a
                break
            index -= size
        else:
            raise AssertionError("completion counts failed to partition ranks")
    return tuple(result)


def eco_labels(state):
    """Rightmost-peak insertion labels: heights immediately before up-steps."""
    level = 0
    labels = []
    for a in state:
        labels.extend(range(level, level + a))
        level += a - 1
    return tuple(labels)


def from_eco_labels(labels):
    """Insert peaks with r old down-steps to the right; no orbit traversal."""
    word = ""
    previous_height = 0
    for r in labels:
        if not 0 <= r <= previous_height:
            raise ValueError("invalid ECO insertion label")
        pos = len(word) - r
        word = word[:pos] + "UD" + word[pos:]
        previous_height = r + 1
    return tuple(len(run) for run in word.split("D")[:-1])


def isometry_pieces(permutation):
    """Minimum disjoint interval-isometry pieces of a permutation.

    Every edge with image difference other than +/-1 forces a cut. All
    remaining runs have constant sign: a sign change would repeat an image.
    """
    return int(bool(permutation)) + sum(
        abs(a - b) != 1 for a, b in zip(permutation, permutation[1:])
    )


def replicated_break_bound(n, *, by_height=False):
    """Proved lower bound from one suffix witness per idle-boundary prefix."""
    m = n - (4 if by_height else 3)
    if m < 2:
        raise ValueError("the stated bound requires a prefix of length >= 2")
    return 1 + catalan_number(m) - catalan_number(m - 1)


def screen(n):
    domain = list(states(n))
    for by_height in (False, True):
        ordered = sorted(domain, key=lambda s: (height(s), s)) if by_height else domain
        indices = {s: i for i, s in enumerate(ordered)}
        permutation = [indices[sweep(s)] for s in ordered]
        yield {
            "n": n,
            "order": "height_lex" if by_height else "lex",
            "states": len(domain),
            "minimum_pieces": isometry_pieces(permutation),
            "proved_lower_bound": replicated_break_bound(n, by_height=by_height)
            if n >= (6 if by_height else 5) else "",
        }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--max-n", type=int, default=10)
    args = parser.parse_args()
    writer = csv.DictWriter(sys.stdout, fieldnames=(
        "n", "order", "states", "minimum_pieces", "proved_lower_bound"))
    writer.writeheader()
    for n in range(1, args.max_n + 1):
        writer.writerows(screen(n))
