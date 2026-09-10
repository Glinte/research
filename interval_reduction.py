"""A sufficient counting-oracle interface, NOT an implemented fast oracle.

P_N = {x in C_L: A^j(x) = R_L for some 0 <= j < N}.
cardinality(N) must return |P_N| exactly.
height_one_count(N) must return |P_N intersect {h=1}| exactly.
"""

from snaperz import catalan_number


def count_from_interval_cardinalities(n, cardinality, height_one_count):
    if n < 1:
        raise ValueError("length must be positive")
    period = cardinality(catalan_number(n))
    if not 1 <= period <= catalan_number(n):
        raise ValueError("invalid orbit cardinality")
    epsilon = 0
    if period % 2 == 0:
        t = period // 2
        epsilon = height_one_count(t + 1) - height_one_count(t)
        if epsilon not in (0, 1):
            raise ValueError("invalid midpoint cardinality difference")
    return {"period": period, "epsilon": epsilon,
            "pulses": (1 + epsilon) * period - n + 1}
