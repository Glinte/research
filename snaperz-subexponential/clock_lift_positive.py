"""A growing lower bound on erasure time of arbitrary positive prefixes."""

from clock_lift_pressure import WINDOW


def _step(u, cap):
    """Minimum of cap and the upper bound on one assembly block."""
    if u == 1:
        return min(cap, 9)
    if u <= 16:
        return min(cap, u+512)
    if u < 141506:
        return min(cap, u+WINDOW)
    if u >= cap.bit_length():
        return cap
    return min(cap, u+WINDOW+(1 << u))


def slack(k):
    """If the first k entries are positive then H >= k + slack(k)."""
    if type(k) is not int or k < 1:
        raise ValueError("positive integer prefix length required")
    d, u = 0, 9
    while k+d+1 > u:
        d += 1
        u = _step(u, k+d+1)
    return d


def logstar(n):
    """Number of iterated base-two ceiling logarithms to reach one."""
    if type(n) is not int or n < 1:
        raise ValueError("positive integer required")
    s = 0
    while n > 1:
        s += 1
        n = (n-1).bit_length()
    return s
