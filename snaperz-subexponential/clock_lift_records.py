"""Lower bounds from the paired final queue, under strict-rise promises."""


def _natural(a, name):
    if type(a) is not int or a < 0:
        raise ValueError(f"{name} must be a nonnegative integer")


def capacity(toll, length=0):
    """Upper bound on arrivals with given reset sum and final queue size."""
    _natural(toll, "reset sum")
    _natural(length, "length")
    if toll % 2:
        raise ValueError("the sum of reset heads must be even")
    return ((2*length+4) << (toll//2)) - toll - length - 4


def minimum_toll(arrivals, length=0):
    """Smallest nonnegative even reset sum consistent with the capacity."""
    _natural(arrivals, "arrivals")
    toll = 0
    while arrivals > capacity(toll, length):
        toll += 2
    return toll


def positive_bound(n):
    """H(x) lower bound at a positive marginal in the even sector."""
    _natural(n, "width")
    if n < 2 or n % 2:
        raise ValueError("a positive even width is required")
    return 2*n - 1 + minimum_toll(n-2)


def record_bound(n):
    """H(O_n) lower bound under the promise H(O_n)>H(O_(n-1))."""
    basic = positive_bound(n)
    if n <= 5376:
        return basic
    if n % 64:
        raise ValueError("a record above 5376 must be divisible by 64")
    return max(basic, 246317 + 16 + 2*(n-1340) + minimum_toll(n-1340))
