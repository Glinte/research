"""Aggregate lower bounds for the erasure clocks of all-one words."""


def _positive(n):
    if type(n) is not int or n < 1:
        raise ValueError("a positive integer width is required")


def delay(n):
    """A lower bound on H_n - n with increments zero or one."""
    _positive(n)
    return max(0, min(n-15, 244838+n.bit_length()-1))


def target(n):
    """At least floor(N/4) widths n <= N have H_n at least this large."""
    return 2*n + max(0, delay(n)//2 - 2)


def sum_bound(n):
    """Integer lower bound on H_1 + ... + H_n."""
    return (3*n*n + n*delay(n) + 4)//4
