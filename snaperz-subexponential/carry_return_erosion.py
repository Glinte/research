"""Marked rank blocks between two saturated circular Fuss profiles."""


def lengths(x, k):
    """Consecutive ranks ending at each rank with positive run starts."""
    a = x.index(0)
    result = [0]*len(x)
    marked = False
    for j in range(1, len(x)):
        i = (a+j) % len(x)
        if x[i] != x[i-1]+k:
            marked = x[i] > 0
        if marked:
            result[i] = result[i-1]+1
    return tuple(result)


def compatible(x, k, elapsed, remaining):
    """Necessary conditions between a binary lift and a saturation."""
    return max(x) <= elapsed+1 and max(lengths(x, k)) <= remaining
