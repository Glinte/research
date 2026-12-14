"""Threshold-two reflection between the two shortest controlled paths."""

from pulse_lift_extension import inverse, sweep


def dual(x):
    """Reflect the ordinary trajectory at its current last position."""
    n = len(x)-1
    k = (2,)*n
    y = x
    for _ in range(x[-1]):
        y = inverse(y, k)
    rows = [y]
    for _ in range(2*n):
        rows.append(sweep(rows[-1], k))
    return tuple(next(i for i in range(2*j+1) if rows[n-j+i][j] <= i)
                 for j in range(n+1))
