"""Direct checks of the packed corrections in colex-seams.md."""

from colex_sweep import increment
from depth_layers import depths
from rank_contour import move
from snaperz import sweep


def first_use(i):
    if i == 4:
        return 7
    return next(t for k, t in ((16, 436), (8, 16), (4, 6), (2, 2), (1, 1))
                if i % k == 0)


def check(n):
    x = (1, 1, 1, n-3) + (0,)*(n-4)
    assert increment(x) == (2, 0, 1, n-3) + (0,)*(n-4)
    d = depths(increment(x))
    for i in range(3, n):
        e = move(d, i)
        assert e[i] == d[i]+1
        d = e
    assert d == depths(sweep(x))
    assert sweep(sweep(sweep(x))) == (n,) + (0,)*(n-1)

    x = (1,)*n
    expected = {i: first_use(i) for i in range(3, n)}
    seen = {}
    for tick in range(1, max(expected.values())+1):
        y = increment(x)
        b = next((j for j, v in enumerate(y) if v >= 2), n)
        d = depths(y)
        for i in range(3, n):
            if i-1-d[i-1] > b:
                e = move(d, i)
                if e != d:
                    seen.setdefault(i, tick)
                d = e
        x = sweep(x)
        assert d == depths(x)
    assert seen == expected


if __name__ == '__main__':
    for width in range(4, 66):
        check(width)
    print('Packed colex corrections verified at widths 4 through 65.')
