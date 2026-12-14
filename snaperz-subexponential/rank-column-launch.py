"""Verify the first arrival rule and construct every type of full descent."""

from collections import Counter
from pathlib import Path
from runpy import run_path

from local_history import inverse

gap = run_path(str(Path(__file__).with_name("rank-column-gaps.py")))


def launch(x, i):
    a = i-1
    while a and x[a] == 1 and x[a-1]:
        a -= 1
    b = i-a-1
    # Only the prefix up to the first terminal hit is needed.
    prefix = x[:a]
    for t in range(b+1):
        if prefix and prefix[-1]:
            return a, b, t, x[a]+t
        if prefix:
            prefix = inverse(prefix)
    return a, b, b+1, x[a]+b+1


def extras(r, h, height):
    if (r+h) % 2:
        yield 0
    else:
        for e in range(1, min(height, r+1)+1):
            if e % 2 or e == r+1:
                yield e


def construct(r, h, height, e):
    q = (h+height) % 2
    if not e or e % 2:
        a = r+3+q if not e else r+2-e+q
        m = a+height-e
        front = (1, m-1)+(0,)*(a-2) if q else (m,)+(0,)*(a-1)
    else:
        a = 1 if q else 2
        m = a+height-e
        front = (m,) if q else (2, m-2)
    x = front+(h+e,)+(1,)*(r+1)+(0,)*(h+height-1)
    return x, a+r+1


def verify_construction(r, h, height, e):
    x, i = construct(r, h, height, e)
    n = len(x)
    assert n % 2 == 0 and sum(x) == n
    assert all(sum(x[:j]) >= j for j in range(n))
    assert gap["sector"](x, i % 2) and x[i]
    assert launch(x, i) == (i-r-1, r, r+1-e, h+r+1)
    for _ in range(2*r+1):
        x = inverse(x)
        assert x[i] == 0
    x = inverse(x)
    assert x[i] == h and sum(x[:i])-i == height


def verify_cycle(rows, counts):
    p = len(rows)
    for i in range(1, len(rows[0])):
        for t, x in enumerate(rows):
            if not x[i] or rows[(t+1) % p][i]:
                continue
            k = 1
            while not rows[(t+k+1) % p][i]:
                k += 1
            y = rows[(t+k+1) % p]
            r, h, height = k//2, y[i], sum(y[:i])-i
            a, b, hit, stock = launch(x, i)
            if not rows[t-1][i] and x[i] == 1 and not b % 2:
                assert x[a] == 1
            for s in range(1, min(stock, b+2)):
                for u in range(b+2-s, b+1+s):
                    assert not rows[(t+u) % p][a+s]
                assert rows[(t+b+1+s) % p][a+s] == stock-s
            for j in range(r+1):
                length = k-2*j
                hits = [u for u in range(2, length) if rows[(t+j+u) % p][i-j-1]]
                if hits:
                    d = b+2-stock
                    assert 3 <= stock <= b+1 and stock % 2
                    assert j < d and (j < d-1 or hits[0] == 2*stock-1)
                    assert r >= b+2+(height == 0)
                    if height == 0:
                        last = length-hits[-1]
                        assert last >= 12 or ((h+j) % 2 and last in (4, 8))
                        if (h+d) % 2:
                            assert r >= b+5+(d == 1)
                            counts["strong"] += 1
                    counts["failed"] += 1
                    counts["sharp_positive" if height else "sharp_zero"] += int(
                        r == b+2+(height == 0))
                    break
            else:
                assert r == b and h == stock-b-1
                assert b+1-hit in extras(r, h, height)
                counts["full"] += 1


if __name__ == "__main__":
    total = 0
    for r in range(21):
        for h in range(1, 9):
            for height in range(11):
                for e in extras(r, h, height):
                    verify_construction(r, h, height, e)
                    total += 1
    print("Constructed", total)
    counts = Counter()
    for n in range(2, 15, 2):
        for rows in gap["cycles"](n):
            verify_cycle(rows, counts)
    print("Alternating through 14", dict(counts))
    packed = Counter()
    root = (40,)+(0,)*39
    rows = [root]
    x = inverse(root)
    while x != root:
        rows.append(x)
        x = inverse(x)
    verify_cycle(rows, packed)
    assert packed["strong"] == 4
    print("Packed 40", dict(packed))
