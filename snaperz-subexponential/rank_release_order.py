"""Pass duration and terminal counts backwards along ordered rank contacts."""

from arithmetic_return_family import inverse_sweep


def packets(lap, low=1, high=None, *, rises=True, rounds=1):
    """Return successive support sizes and final packets from a supplied lap.

    Phase keys are 1,...,p with the root at p. The first step for each
    observation s-1 sends it to the last selected event strictly before s.
    """
    if high is None:
        high = lap.n-1
    if not 1 <= low <= high < lap.n or type(rounds) is not int or rounds < 1:
        raise ValueError("need a nonempty proper band and positive round count")
    masks = lap.rise_masks if rises else lap.masks
    pending = None
    counts = []
    for _ in range(rounds):
        for i in range(low, high+1):
            bit = 1 << i
            preceding = next(t for t in range(len(masks), 0, -1) if masks[t-1] & bit)
            combined = {}
            for t, x in enumerate(lap.rows, 1):
                if pending is None:
                    d, v = 1, int(x[-1] == lap.n-1)
                else:
                    d, v = pending.get(t, (0, 0))
                if d:
                    old, visits = combined.get(preceding, (0, 0))
                    combined[preceding] = old+d, visits+v
                if masks[t-1] & bit:
                    preceding = t
            pending = combined
            counts.append(len(combined))
    return counts, pending


def reverse_packets(n, low=1, high=None, *, rises=True):
    """Generate packets (phase, duration, visits) with O(n) integer registers.

    The nonpositive phase is measured backwards from the packed root.
    Injection ends at the first return to the chosen point on the ramp.
    """
    if high is None:
        high = n-1
    if not 1 <= low <= high < n:
        raise ValueError("need a nonempty proper band")
    offset = n-low if rises else high-low+1
    x = start = (n-offset,) + (1,)*offset + (0,)*(n-1-offset)
    phase = offset
    inject = True
    pending = [(0, 0)]*n
    while True:
        x = inverse_sweep(x)
        phase -= 1
        if inject:
            d, v = pending[low]
            pending[low] = d+1, v+x[-1]
        # A packet sent to the next cut waits for a strictly earlier tick.
        index = 0
        prev = -1
        event = 0
        for i, size in enumerate(x):
            if size:
                if i == prev+1:
                    event |= 1 << index
                if not rises:
                    event |= ((1 << (size-1))-1) << (index+1)
                index += size
                prev = i
        for i in range(high, low-1, -1):
            if pending[i][0] and event & (1 << i):
                d, v = pending[i]
                pending[i] = 0, 0
                if i == high:
                    yield phase, d, v
                else:
                    length, hits = pending[i+1]
                    pending[i+1] = length+d, hits+v
        if x == start:
            inject = False
        if not inject and x[0] == n:
            assert not any(d for d, _ in pending)
            break
