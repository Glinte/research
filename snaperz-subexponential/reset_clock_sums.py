"""Exact diagnostics for sums of periodic reset pulses.

Input is an already-discovered complete reset word. No construction of the
canonical word or period is hidden in the compression routines.
"""

from collections import Counter
from fractions import Fraction
from math import gcd


def factor(n):
    if n < 1:
        raise ValueError("positive period required")
    factors, candidate = {}, 2
    while candidate * candidate <= n:
        while n % candidate == 0:
            factors[candidate] = factors.get(candidate, 0) + 1
            n //= candidate
        candidate += 1
    if n > 1:
        factors[n] = factors.get(n, 0) + 1
    return factors


def divisors(factors):
    result = [1]
    for prime, exponent in factors.items():
        result = [d * prime ** e for d in result for e in range(exponent + 1)]
    return sorted(result)


def project_to_period(period, clocks):
    """Average over period-shifts; equals the input only if it is p-periodic."""
    if period < 1:
        raise ValueError("positive period required")
    combined = Counter()
    for modulus, residue, coefficient in clocks:
        if modulus < 1:
            raise ValueError("positive clock modulus required")
        common = gcd(period, modulus)
        combined[common, residue % common] += Fraction(coefficient) * Fraction(common, modulus)
    return [(m, r, c) for (m, r), c in sorted(combined.items()) if c]


def reset_word(heads):
    if not heads:
        raise ValueError("nonempty lap required")
    return tuple(heads[(t + 1) % len(heads)] - h + 1 for t, h in enumerate(heads))


def positive_support_bound(word):
    """List every supported proper divisor coset; no heuristic atom search."""
    period = len(word)
    if not period or any(x < 0 for x in word):
        raise ValueError("a nonnegative nonempty word is required")
    support = [t for t, weight in enumerate(word) if weight]
    covered, atoms, maximum = set(), [], 1
    scanned = 0
    for modulus in divisors(factor(period))[:-1]:
        occupancy = Counter(t % modulus for t in support)
        scanned += len(support)
        size = period // modulus
        for residue, count in sorted(occupancy.items()):
            if count == size:
                atoms.append((modulus, residue, size))
                covered.update(range(residue, period, modulus))
                maximum = max(maximum, size)
    essential = len(support) - len(covered)
    lower = essential + (len(covered) + maximum - 1) // maximum
    return {"support": len(support), "proper_supported_cosets": len(atoms),
            "maximum_coset_size": maximum, "essential_singletons": essential,
            "clock_count_lower_bound": lower,
            "exact_minimum_if_no_proper_cosets": len(support) if not atoms else None,
            "support_residue_updates": scanned}


def signed_bounds(word):
    """Prime-factor distance certificates for arbitrary signed pulse clocks."""
    period = len(word)
    if not period:
        raise ValueError("nonempty word required")
    records = []
    for prime, exponent in factor(period).items():
        base_period = period // prime
        outside_atom_capacity = period // prime ** exponent
        distance = 0
        for residue in range(base_period):
            counts = Counter(word[residue::base_period])
            distance += prime - max(counts.values())
        records.append({"prime": prime, "exponent": exponent,
                        "base_period": base_period, "distance": distance,
                        "outside_atom_capacity": outside_atom_capacity,
                        "clock_count_lower_bound":
                            (distance + outside_atom_capacity - 1) // outside_atom_capacity})
    return records


def signed_prime_power_optimum(word):
    """Optimal signed divisor-clock sum by exact tree dynamic programming.

    The integer leaf values and zero suffice as cumulative node labels.
    Returned clocks are (modulus, residue, coefficient). Negative weights
    are permitted. The polynomial-time cost is in the supplied word length.
    """
    period = len(word)
    factors = factor(period)
    if len(factors) > 1:
        raise ValueError("the exact optimizer requires a prime-power period")
    prime = next(iter(factors), 2)
    labels = sorted(set(word) | {0})
    if len(factors) == 1 and next(iter(factors.values())) == 1:
        frequencies = Counter(word)
        baseline = min(labels, key=lambda value: (
            int(value != 0) + period - frequencies[value], value != 0, value))
        clocks = ([(1, 0, baseline)] if baseline else []) + [
            (period, time, value - baseline) for time, value in enumerate(word) if value != baseline]
        assert evaluate_clocks(period, clocks) == tuple(word)
        return {"minimum_clocks": len(clocks), "clocks": clocks,
                "tree_nodes": period + 1, "labels": len(labels),
                "dp_child_label_additions": 0, "prime_frequency_shortcut": True}
    tables, children, work = {}, {}, 0

    def solve(modulus, residue):
        nonlocal work
        key = (modulus, residue)
        if modulus == period:
            tables[key] = {parent: int(parent != word[residue]) for parent in labels}
            return
        child_keys = [(modulus * prime, residue + j * modulus) for j in range(prime)]
        children[key] = child_keys
        for child in child_keys:
            solve(*child)
        scores = {value: sum(tables[child][value] for child in child_keys) for value in labels}
        best = min(scores.values())
        tables[key] = {parent: min(scores[parent], 1 + best) for parent in labels}
        work += len(labels) * len(child_keys)

    solve(1, 0)
    clocks = []

    def trace(key, parent):
        modulus, residue = key
        if modulus == period:
            value = word[residue]
        else:
            value = min(labels, key=lambda value: (
                int(value != parent) + sum(tables[child][value] for child in children[key]),
                value != parent, value))
        if value != parent:
            clocks.append((modulus, residue, value - parent))
        for child in children.get(key, ()):
            trace(child, value)

    trace((1, 0), 0)
    optimum = tables[(1, 0)][0]
    assert len(clocks) == optimum
    assert evaluate_clocks(period, clocks) == tuple(word)
    return {"minimum_clocks": optimum, "clocks": clocks, "tree_nodes": len(tables),
            "labels": len(labels), "dp_child_label_additions": work}


def evaluate_clocks(period, clocks):
    result = [Fraction(0)] * period
    for modulus, residue, coefficient in clocks:
        if modulus < 1 or period % modulus or not 0 <= residue < modulus:
            raise ValueError("expected a divisor clock in normalized form")
        for time in range(residue, period, modulus):
            result[time] += coefficient
    return tuple(result)


def head_from_clocks(initial, time, clocks):
    return initial - time + sum(
        coefficient * ((time - 1 - residue) // modulus - (-1 - residue) // modulus)
        for modulus, residue, coefficient in clocks)


def sparse_twice_prime_optimum(word):
    """Exact signed optimum if zero pairs dominate the singleton solution.

    Return None if this certificate does not apply, not an estimated optimum.
    """
    period = len(word)
    if period % 2 or period < 6:
        return None
    half = period // 2
    if factor(half) != {half: 1} or half == 2:
        return None
    support = sum(value != 0 for value in word)
    zero_pairs = sum(word[r] == word[r + half] == 0 for r in range(half))
    if zero_pairs < support:
        return None
    clocks = []
    for residue in range(half):
        a, b = word[residue], word[residue + half]
        if a == b:
            if a:
                clocks.append((half, residue, a))
        else:
            if a:
                clocks.append((period, residue, a))
            if b:
                clocks.append((period, residue + half, b))
    assert evaluate_clocks(period, clocks) == tuple(word)
    return {"minimum_clocks": len(clocks), "clocks": clocks,
            "zero_pairs": zero_pairs, "support": support,
            "certificate": "every nonzero parity baseline costs more than the singleton solution"}
