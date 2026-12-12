"""Excursions through the last few levels of a canonical trajectory."""

from itertools import accumulate

from arithmetic_return_family import inverse_sweep
from crossing_duality import retiming_word
from depth_layers import capped_inverse
from snaperz import sweep


def head_reflection(x):
    """Apply A^(1-H) D locally when H head particles have a wide empty gap."""
    h, n = x[0], len(x)
    r = n-h
    if not h or any(x[1:r+1]):
        raise ValueError("the head needs at least n-head empty sites after it")
    return x[:r+1] + sweep(retiming_word(x[r+1:]))


def wall_entry(heights, s):
    """Return excursion radius, or zero. Argument excludes both endpoint zeros."""
    cap = len(heights)-s
    if heights[0] != cap or heights[1] != cap:
        return 0
    d = 1
    while d < s and heights[d+1] == cap:
        d += 1
    if any(heights[j] != cap+d-j for j in range(d+1, s+1)):
        return 0
    return d


def after_excursion(heights, s, d):
    """Bypass the 2d ordinary inverse steps and count the source terminal visits."""
    cap = len(heights)-s
    prefix = ()
    for _ in range(d):
        prefix = inverse_sweep(prefix+(1,))
    tail = tuple(1+b-a for a, b in zip(heights[s:], heights[s+1:]+(0,)))
    visits = 0
    for _ in range(2*d):
        visits += tail[-1]
        tail = inverse_sweep(tail)
    x = prefix+(cap+1,)+(0,)*(s-d)+tail
    return tuple(accumulate(a-1 for a in x[:-1])), visits


def wall_count(n, s):
    """Use depth n-1-s with local endpoint and clock corrections."""
    if type(s) is not int or s not in (2, 4, 8, 16) or type(n) is not int or n < 2*s:
        raise ValueError("expected s in {2,4,8,16} and width n>=2s")
    row = (0,)*(n-1)
    t = visits = 0
    while True:
        d = wall_entry(row, s)
        if d:
            row, extra = after_excursion(row, s, d)
            visits += extra
            t += 2*d
        else:
            visits += row[-1] == 0
            row = capped_inverse(row, n-1-s)
            t += 1
        if not any(row):
            epsilon = visits % 2
            return dict(period=t, epsilon=epsilon, pulses=(1+epsilon)*t-n+1)


def uncorrected_wall(n, s):
    """Run the capped orbit itself when all excursion endpoints agree."""
    if (type(n) is not int or type(s) is not int or s not in (2, 4)
            or n < 2*s or (s == 4 and n % 2)):
        raise ValueError("expected s=2, n>=4 or s=4, even n>=8")
    row = (0,)*(n-1)
    q = visits = corrections = exception = 0
    while True:
        d = wall_entry(row, s)
        if d and d != s:
            # One extra visit to a radius-s/2 entry is possible per lap.
            assert not exception and d == s//2
            exception = 1
            tail = tuple(1+b-a for a, b in zip(row[s:], row[s+1:]+(0,)))
            for _ in range(d):
                corrections += tail[-1]
                tail = inverse_sweep(tail)
        visits += row[-1] == 0
        row = capped_inverse(row, n-1-s)
        q += 1
        if not any(row):
            p = q+s+exception*(s//2)
            epsilon = (visits+corrections) % 2
            return dict(period=p, epsilon=epsilon, pulses=(1+epsilon)*p-n+1,
                        capped_period=q, exception=exception)
