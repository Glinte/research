"""Finite right-edge tests for consecutive erasure from shallow words."""

from queue_cycles import step


def column(b, x):
    """Lift one open column of T, starting with x."""
    a = [x]
    for s, d in enumerate(b[1:]):
        c = b[s]
        x = min(x, c) if d < c else c+1-(x == c+1)
        a.append(x)
    return tuple(a)


def counts(t, levels, k=1, paired=False):
    """Count surviving columns when T^t must end with specified low heights."""
    q = {(0,)*(t+1)}
    for j in range(1, levels+1):
        q = {a for b in q for i in range(b[0]+2)
             if (a := column(b, i))[-1] <= k
             and (not paired or not j % 2 or a[-1] == 1)}
        yield len(q)


def run(x):
    """First run of ones output on the zero drive."""
    n = len(x)
    for j in range(n):
        y, x = step(x, 0)
        if not y:
            return j
    return n
