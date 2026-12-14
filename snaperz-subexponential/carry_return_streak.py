"""Reversed erasure paths carried by an all-one trajectory.

See carry-return-streak.md for the width reductions. Times in a path count
only the reverse steps that do not extend the marked prefix.
"""

from snaperz import sweep


def period_plus_run(n):
    """Lower bound for the packed period plus its final deletion run."""
    if type(n) is not int or n < 5376:
        raise ValueError("an integer width at least 5376 is required")
    m = n-5376
    bonus = m.bit_length()-5 if m >= 1 << 14 else 0
    return 3*n+243765-2*(n % 64)+bonus


def paths(n, origins, ticks):
    """Return all possible extensions before the given number of idle ticks.

    An entry maps a current cut to its initial cut and the list of times at
    which one was appended. No appending at time zero is allowed. Return also
    the largest displacement tested, including branches that did not survive.
    """
    if ticks < 0 or n < 1:
        raise ValueError('bad size or horizon')
    row = (1,)*n
    active = {r: (r, ()) for r in origins}
    if any(not 1 <= r <= n for r in active):
        raise ValueError('bad origin')
    distance = 0
    for t in range(ticks):
        if t:
            for m in range(1, n):
                if m in active and row[m] == 1:
                    r, word = active[m]
                    # The target ends in one, whereas every old cut ends in
                    # zero. Its only possible horizontal predecessor is m.
                    active[m+1] = r, word+(t,)
                    distance = max(distance, m+1-r)
        row = sweep(row)
        active = {m: data for m, data in active.items() if not row[m-1]}
    return active, distance


def deletions(n, ticks):
    """Ordinary erasure times through ticks."""
    row = (1,)*n
    times = []
    for i in range(1, ticks+1):
        if not row:
            break
        row = sweep(row)
        if row[-1]:
            times.append(i)
            row = row[:-1]
    return tuple(times)


def certificate():
    """Finite calculation for all sufficiently long final runs."""
    t = 2511
    return (deletions(64, t), deletions(96, t),
            paths(192, range(65, 97), t))


if __name__ == '__main__':
    print(certificate())
