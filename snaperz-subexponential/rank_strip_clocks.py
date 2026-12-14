"""Audit primitive edge periods and the return residues they distinguish."""

from math import gcd, lcm

from rank_cover import step


def primitive(bits):
    """Least cyclic period of a nonempty binary word."""
    n = len(bits)
    if not n:
        raise ValueError("need a nonempty word")
    return next(d for d in range(1, n + 1) if n % d == 0 and bits[d:] == bits[:-d])


def spectrum(first):
    """Literal isolated period and collision periods, keyed by right site."""
    states = [set(first)]
    row = step(first)
    while row != first:
        states.append(set(row))
        row = step(row)
    periods = {
        e: primitive([e in sites and e - 1 in sites for sites in states])
        for e in range(first[0] + 1, max(map(max, states)) + 1)
    }
    return len(states), periods


def assign(periods, bound):
    """L and pairwise coprime reduced factors, one per selected edge."""
    clock = lcm(*range(1, bound + 1))
    reduced = {e: p // gcd(p, clock) for e, p in periods.items()}
    powers = {}
    for e, value in reduced.items():
        factor = 2
        while value > 1:
            if factor * factor > value:
                factor = value
            power = 1
            while value % factor == 0:
                value //= factor
                power *= factor
            if power > powers.get(factor, (1,))[0]:
                powers[factor] = power, e
            factor += 1
    assigned = {}
    for power, e in powers.values():
        assigned[e] = assigned.get(e, 1) * power
    return clock, assigned
