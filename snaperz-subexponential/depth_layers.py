"""Dyck depth layers and their powers. Each active run uses binary prefix XOR."""

from controlled_peak import occupancies, positions


def depths(x):
    return tuple(i-p for i, p in enumerate(positions(x)))


def state(d):
    return occupancies(i-a for i, a in enumerate(d))


def _runs(d, h):
    """Maximal runs of depth h vertices and depth h+1 leaves."""
    start = None
    for i, a in enumerate(d):
        if a == h or (a == h+1 and (i+1 == len(d) or d[i+1] <= h+1)):
            if start is None:
                start = i
        elif start is not None:
            yield start, i
            start = None
    if start is not None:
        yield start, len(d)


def layer_power(d, h, exponent=1):
    """Apply a single depth layer to a valid depth word any integer number of times."""
    if type(h) is not int or h < 0 or type(exponent) is not int:
        raise ValueError("expected nonnegative depth and signed integer exponent")
    out = list(d)
    for start, end in _runs(d, h):
        size = end-start
        # The inverse is 1+S for a right shift S with zero fill.
        power = -exponent % (1 << (size-1).bit_length())
        a = [int(x == h) for x in d[start:end]]
        shift = 1
        while power:
            if power & 1:
                for j in range(size-1, shift-1, -1):
                    a[j] ^= a[j-shift]
            power >>= 1
            shift <<= 1
        out[start:end] = [h+1-b for b in a]
    return tuple(out)


def layer_period(d, h):
    """Order on this word, from the first depth h in each eligible run."""
    longest = 1
    for start, end in _runs(d, h):
        for i in range(start, end):
            if d[i] == h:
                longest = max(longest, end-i)
                break
    return 1 << (longest-1).bit_length()


def layered(x, order):
    """Each layer is a prefix XOR pass. Order 0,...,n-2 gives A."""
    d = depths(x)
    for h in order:
        d = layer_power(d, h)
    return state(d)


def capped_inverse(heights, cap):
    """Simultaneous inverse on the n-1 interior prefix surpluses in [0,cap]."""
    return tuple(b if a == b+1 else a if b == cap or b == c+1 else b+1
                 for a, b, c in zip((0,)+heights, heights, heights[1:]+(0,)))


def capped_count(n):
    """Recover the ordinary clock by removing its unique maximum depth state."""
    if type(n) is not int or n < 2:
        raise ValueError("expected width at least two")
    heights = (0,)*(n-1)
    epsilon = q = 0
    while True:
        epsilon ^= heights[-1] == 0
        heights = capped_inverse(heights, n-2)
        q += 1
        if not any(heights):
            p = q+1
            return dict(period=p, epsilon=epsilon, pulses=(1+epsilon)*p-n+1)
