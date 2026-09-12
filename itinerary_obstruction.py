"""Checks for the all-length short-itinerary separation theorem (Round 42).

Distinct Catalan states have different branch itineraries within 2*n-3 sweeps.
The proof uses a strictly decreasing potential, not exhaustive enumeration.
"""

import argparse
import json

from event_audit import gate
from snaperz import states


def _catalan(x):
    total = 0
    for i, a in enumerate(x, 1):
        if type(a) is not int or a < 0:
            return False
        total += a
        if total < i:
            return False
    return bool(x) and total == len(x)


def separation_potential(x, y):
    if len(x) != len(y) or x == y or not _catalan(x) or not _catalan(y):
        raise ValueError("two distinct Catalan states of equal length are required")
    j = next(i for i, (a, b) in enumerate(zip(x, y)) if a != b)
    return min(sum(x[:j + 1]), sum(y[:j + 1])) + j


def labelled_sweep(x):
    events = []
    for i in range(len(x) - 1):
        x, event = gate(x, i)
        events.append(event[:2])
    return x, tuple(events)


def audit_signatures(n):
    if type(n) is not int or n < 2:
        raise ValueError("length must be at least two")
    horizon = 2 * n - 3
    signatures = []
    for initial in states(n):
        x, signature = initial, []
        for _ in range(horizon):
            x, events = labelled_sweep(x)
            signature.append(events)
        signatures.append((tuple(signature), initial))
    signatures.sort()
    maximum, witness = -1, None
    for (first, x), (second, y) in zip(signatures, signatures[1:]):
        shared = next((i for i, (a, b) in enumerate(zip(first, second)) if a != b), horizon)
        if shared >= horizon:
            raise AssertionError("distinct states share a full distinguishing window")
        if shared > maximum:
            maximum, witness = shared, (x, y)
    return {"length": n, "states": len(signatures), "distinguishing_sweeps": horizon,
            "max_common_sweeps": maximum, "witness": witness}


def grammar_rule_lower_bound(n, period):
    """Conservative binary-SLP rule bound from the proved substring lemma.

    For n>=3 and p>=b=2n-3, p <= (s+1)*(b*(n-1)-1), where s is
    the number of rules in any positive canonical return grammar.
    """
    if type(n) is not int or n < 1 or type(period) is not int or period < 1:
        raise ValueError("positive length and period required")
    if n < 3 or period < 2 * n - 3:
        return 0
    divisor = (2 * n - 3) * (n - 1) - 1
    return max(0, (period + divisor - 1) // divisor - 1)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--max-n", type=int, default=8)
    args = parser.parse_args()
    for n in range(2, args.max_n + 1):
        print(json.dumps(audit_signatures(n), sort_keys=True), flush=True)


if __name__ == "__main__":
    main()
