"""Backward terminal times at one missing colex correction."""

from snaperz import sweep


def first_back(d, period, extra):
    """First terminal through 2d+extra ticks, or None.

    Start with d+1 ones. In reverse tick q execute H_d through H_2
    in decreasing order, followed by H_1 only at q = 1 mod period.
    This computes the first preceding positive terminal time when
    0 <= extra <= period.
    """
    if any(type(x) is not int for x in (d, period, extra)):
        raise ValueError("integer parameters required")
    if min(d, period) < 1 or not 0 <= extra <= period:
        raise ValueError("bad width, period or observation horizon")

    delay = -d % period
    if not delay:
        return 2*d
    if max(delay, d) > extra:
        return None

    x = (1,)*d
    for _ in range(delay):
        x = sweep(x)
    if x[0] != 1:
        return None
    v = (x[1]+1,) + x[2:] + (0,) if d > 1 else (1,)
    for offset in range(delay, extra+1):
        v = sweep(v)
        if v[-1]:
            return 2*d+offset
    return None


def _window(n, ticks):
    x = (1,)*n
    record = []
    for _ in range(ticks):
        x = sweep(x)
        record.append(x[-1])
    return bytes(record)


def _erasure(n, ticks):
    x = (1,)*n
    record = []
    for _ in range(ticks):
        x = sweep(x)
        record.append(x[-1])
        if x[-1]:
            x = x[:-1]
    return bytes(record)


def forward_bound():
    """Verify the finite certificate for single deletions off the 32-grid."""
    assert _erasure(32, 856) == _erasure(64, 856)
    words = {n: _window(n, 856) for n in range(1, 64)}
    worst = (0, 0, 0)
    for d, source in words.items():
        for m in range(2, 32, 2):
            target = words[32+(d+m)%32]
            first = next(i+1 for i, (a, b) in enumerate(zip(source, target))
                         if a != b)
            worst = max(worst, (first, m, d))
    assert worst[0] == 856
    for m in range(32, 430, 2):
        x = (1,)*m
        for _ in range(856):
            x = sweep(x)
            assert x != (1,)*m
    return worst


if __name__ == "__main__":
    print("Maximum disagreement tick, deleted rank residue, suffix width",
          forward_bound())
