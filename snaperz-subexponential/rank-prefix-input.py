"""Reconstruct all strips by terminal changes on full inverse cycles."""

from collections import Counter

from arithmetic_return_family import inverse_sweep
from snaperz import states, sweep


def lap(x):
    rows = [x]
    y = sweep(x)
    while y != x:
        rows.append(y)
        y = sweep(y)
    return rows[:1] + rows[:0:-1]


def endpoint(rows, r, counts):
    """Derive the virtual terminal and its input from actual positive runs."""
    p = len(rows)
    start = next((t for t, row in enumerate(rows) if row[r] == 0), None)
    signal = [0]*p
    if start is None:
        counts["permanent"] += 1
        return [1]*p, signal
    y = [0]*p
    for k in range(p-1, 0, -1):
        t = (start+k) % p
        if rows[t][r]:
            y[t] = y[(t+1) % p] + (rows[t][r-1] > 0)
            assert y[t] > 0
            if not rows[t-1][r]:
                change = y[t]-rows[t][r]
                signal[t-1] = change
                counts["births"] += 1
                counts["changes"] += int(change != 0)
    assert sum(signal) == 0
    return y, signal


def check(rows, counts):
    """Check all l, r. Reverse every step using only the two input letters."""
    n = len(rows[0])
    counts["cycles"] += 1
    counts["rows"] += len(rows)
    for r in range(1, n):
        y, signal = endpoint(rows, r, counts)
        for t, row in enumerate(rows):
            after = rows[(t+1) % len(rows)]
            current = row[:r]+(y[t],)
            target = after[:r]+(y[(t+1) % len(rows)],)
            assert r+1 <= sum(current) <= n
            assert (row[r] > 0) == (y[t] > 0)
            assert sum(target)-sum(current) == signal[t]
            for left in range(r+1):
                flux = sum(row[:left])-sum(after[:left])
                # The isolated last pile can exceed one on a shortened row.
                trial = list(inverse_sweep(current[left:]))
                trial[0] += flux
                trial[-1] += signal[t]
                assert tuple(trial) == target[left:]
                back = list(target[left:])
                back[-1] -= signal[t]
                back[0] -= flux
                assert sweep(back) == current[left:]
                counts["strips"] += 1


if __name__ == "__main__":
    small = Counter()
    for width in range(1, 11):
        seen = set()
        for root in states(width):
            if root not in seen:
                cycle = lap(root)
                seen.update(cycle)
                check(cycle, small)
    print("All cycles through 10", dict(small))
    packed = Counter()
    for width in range(1, 25):
        check(lap((width,)+(0,)*(width-1)), packed)
    print("Packed laps through 24", dict(packed))
