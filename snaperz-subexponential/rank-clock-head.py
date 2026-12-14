"""Splice packed laps into an open head and check the two clocks directly."""

from functools import cache
from itertools import product

from snaperz import catalan_number, states, sweep


@cache
def lap(h):
    x = (h,) + (0,) * (h-1)
    rows = [x]
    while (x := sweep(x)) != rows[0]:
        rows.append(x)
    return rows[:1] + rows[:0:-1]


def splice(n, d, m, widths, distinct=False):
    assert 1 <= d < m < n and all(d < h < n for h in widths)
    rows = lap(n)[:d+1]
    for h in reversed(widths):
        x = lap(h)
        rows.extend(x[d+1:] + x[:d+1])
    rows.extend(lap(m)[d+1:len(lap(m))-m+2])
    for h in widths:
        x = lap(h)
        rows.extend(x[2-h:] + x[:2-h])
    rows.extend(lap(n)[2-n:])
    padded = [x + (1,)*(n-len(x)) for x in rows]
    if distinct:
        used = set(padded[:d+1] + padded[1-n:])
        tails = {}
        for t in range(d+1, len(rows)-n+1):
            prefix = rows[t][:d+1]
            head = prefix + (0,)*(sum(prefix)-d-1)
            if prefix not in tails:
                tails[prefix] = states(n-sum(prefix))
            padded[t] = next(head+z for z in tails[prefix] if head+z not in used)
            used.add(padded[t])
        assert len(set(padded)) == len(rows)
    return padded


def pair(x, j):
    return int(bool(x[j-1])), int(bool(x[j]))


def check(n, d, rows):
    period = len(rows)
    assert rows[:d+1] == lap(n)[:d+1]
    for a in range(n):
        assert rows[-a] == lap(n)[-a]
    for t, x in enumerate(rows):
        y = rows[(t+1) % period]
        assert (x[0] == n) == (t == 0)
        assert sweep(y)[:d] == x[:d]
        assert sum(x) == n and all(sum(x[:j]) >= j for j in range(1, n))
        p = 0
        for i in range(d):
            left = x[i-1] if i else 0
            want = (1 - bool(left) + x[i]*bool(x[i+1])
                    if x[i] else max(0, left-1))
            assert y[i] == want
            for rank in range(p+1, p+x[i]+1):
                dual = rows[-(t+n-rank) % period]
                assert sum(dual[:i]) < rank <= sum(dual[:i+1])
            j = i+1
            p += x[i]
            assert j <= p <= n
            if j == d:
                assert (p < n if x[j] else p > j)
            b = t+n-p
            end = t+1+n-sum(y[:j])
            bits = pair(x, j)
            got = [pair(rows[-a % period], j) for a in range(b, end)]
            want = [] if bits == (1, 1) else [bits]+[(1, 1)]*max(0, x[i]-1)
            assert got == want
            r = sum(pair(rows[-a % period], j) != (1, 1)
                    for a in range(b+1, t+n-j+1))
            assert r < j*(j+1)//2
    return d*period


def binary_words(m, k):
    p, q = len(lap(m)), len(lap(m+1))
    widths = []
    for bits in product(range(2), repeat=k):
        widths.append(m)
        for bit in bits:
            widths.append(m+1)
            widths.extend([m]*(1+bit))
        widths.append(m+1)
    widths.extend([m]*(k+2))
    return widths, (k+1)*(2*p+q)


def check_words(n, d, m, k):
    widths, size = binary_words(m, k)
    rows = splice(n, d, m, widths, distinct=True)
    assert len(rows) < catalan_number(n)
    for j in range(1, d+1):
        mask = bytes(pair(x, j) == (1, 1) for x in rows)
        factors = {mask[i:i+size] for i in range(len(rows)-size+1)}
        assert len(factors) >= len(lap(m))*(1 << k)
    return check(n, d, rows)


if __name__ == "__main__":
    count = ticks = 0
    for n in range(4, 14):
        for d in range(1, n-2):
            for size in range(4):
                for widths in product((d+1, d+2), repeat=size):
                    ticks += check(n, d, splice(n, d, d+2, widths))
                    count += 1
    print(count, "open heads checked on", ticks, "edge ticks")
    for d in range(1, 7):
        print(d, "sites, binary construction on", check_words(17, d, d+2, 4), "edge ticks")
