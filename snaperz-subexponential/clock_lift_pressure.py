"""Mandatory zero bits when a binary drive goes through many singletons."""

from queue_cycles import step

WINDOW = 10_775_540
DEPTH = 336_991
OVERFLOW = WINDOW + 2*DEPTH


def _extra(n):
    if type(n) is not int or n < WINDOW:
        raise ValueError(f"an integer width >= {WINDOW} is required")
    r = n-WINDOW
    low, high = -1, 54*(r+1).bit_length()
    while high-low > 1:
        mid = (low+high)//2
        j = (mid+34)//54
        if r < (2*mid+j+7) << (j+6):
            high = mid
        else:
            low = mid
    return high


def pressure(n):
    """Linear horizon and a zero-count lower bound for P^n of any input."""
    extra = _extra(n)
    return DEPTH+(n-WINDOW)//64, 141506+extra


def short_pressure(n):
    """A sublinear horizon certifying the same mandatory zeros."""
    extra = _extra(n)
    if not extra:
        return DEPTH, 141506
    last = extra-1
    d = 64 << ((last+34)//54)
    return DEPTH+max(0, 2*last+d-194629), 141506+extra


def overflow_pressure(n):
    """Lower bound on paid inverse sweeps after n normalized B extensions."""
    if type(n) is not int or n < OVERFLOW:
        raise ValueError(f"an integer width >= {OVERFLOW} is required")
    q, r = divmod(n-OVERFLOW, 66)
    return pressure(WINDOW+64*q+min(r, 63))[1]


def checkpoint_counts():
    """Replay the three known branches, keeping their initial phase counts."""
    stops = {"0": 246317, "10": 142383, "11": 336991}
    pending = [(0, (1,), 0, "")]
    while pending:
        t, tile, ones, path = pending.pop()
        while t != stops.get(path):
            if t >= DEPTH or len(tile) > 64:
                raise ArithmeticError("branch outside the window")
            a, x = step(tile, 0)
            b, y = step(tile, 1)
            if a == b:
                tile = y if a else x
                ones += a
            elif a:
                tile = x+y
            else:
                pending.append((t+1, y, ones+1, path+"1"))
                path += "0"
                tile = x
            t += 1
        yield path, t, tile, ones


if __name__ == "__main__":
    for path, t, tile, ones in checkpoint_counts():
        print(path, t, len(tile), tile[0], ones, t-ones-63)
