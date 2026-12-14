"""Nonblocking contacts on the smallest larger even packed lap. See paired-gap.md."""

from paired_arch import walks
from paired_layers import masks, step
from snaperz import sweep


KERNELS = {4, 8, 16}


def listed(r):
    if r in KERNELS:
        return None
    if r % 4:
        return 4
    if r % 16 == 12:
        return 18
    if r % 16 == 4:
        return 438
    if r in {24, 32, 64}:
        return {24: 472, 32: 1909, 64: 367181}[r]
    return {8: 457, 16: 455, 24: 1381, 0: 4867}[r % 32]


def check_shortest_extension(r):
    """For n=r+2 the right mark of the tested contact is the last one."""
    m = r//2+1
    x = (1 << m)-1
    schedule = masks(m)
    expected = listed(r)
    cap = {4: 14, 8: 32, 16: 468}[r] if expected is None else expected+1
    for q in range(r+cap):
        parity = (m-1+q) % 2
        if q >= r:
            top = x.bit_length()-1
            if top % 2 == parity and top >= 3 and x >> (top-3) == 12:
                assert q-r == expected
                return
        x = step(x, schedule[parity])
    assert expected is None


def check_translation():
    x, y = (1,)*128, (1,)*160
    for _ in range(4868):
        x, y = sweep(x), sweep(y)
        assert x[-1] == y[-1]
        if x[-1]:
            x, y = x[:-1], y[:-1]
    assert len(x) >= 96 and len(y) == len(x)+32


def check_retiming():
    for m in range(3, 14):
        h = walks(2*m)
        p = len(h[0])
        x = (1,)*(2*m)
        for t in range(p):
            y = sweep(x)
            old = [j for j, a in enumerate(x) for _ in range(a)]
            new = [j for j, a in enumerate(y) for _ in range(a)]
            for i in range(1, m-1):
                r = 2*i+2
                q = (t+m+i) % p
                unblocked = h[i][q] == h[i+1][q] and h[i][q]-h[i-1][q] >= 4
                z = old[r-1]
                assert unblocked == (z == old[r] and z % 2 == t % 2 and z-new[r-3] >= 2)
            x = y
        assert x == (1,)*(2*m)


if __name__ == '__main__':
    check_retiming()
    check_translation()
    for r in range(4, 164, 2):
        check_shortest_extension(r)
    print('verified the nonblocking contacts through cut 162 and the 32-site translation')
