"""Construct every allowed gap type and check the descent on small cycles."""

from collections import Counter

from local_history import inverse
from snaperz import states, sweep


def allowed(r, h):
    return r >= 5 or (h+r) % 2 == 1


def witness(r, h):
    """Return a row with a drop at i = n-h and arrival h after 2r+1 zeros."""
    if h < 1 or r < 0 or not allowed(r, h):
        raise ValueError("unavailable gap parameters")
    if (r+h) % 2:
        return (h,) + (1,)*(r+1) + (0,)*(h-1)
    if h == 1:
        if r == 7:
            return (1, 3, 0, 0, 1, 1, 1, 1)
        return witness((r-1)//2, 1)[:-1] + (3, 0, 0) + (1,)*(r-1)
    a = r+2+h % 2
    front = (1, a-1) if h % 2 else (a, 0)
    middle = (h-2, 1, 3) if h > 2 else (2, 0, 2)
    return front + (0,)*(a-2) + middle + (1,)*(r-2) + (0,)*(h-1)


def sector(x, phase):
    if phase == 0 and (x[0] % 2 or x[-1]):
        return False
    for j in range(1-phase, len(x)-1, 2):
        a, b = x[j:j+2]
        if not ((a == 0 and b % 2 == 0) or (a % 2 and b % 2)):
            return False
    return True


def verify_witness(r, h):
    x = witness(r, h)
    n = len(x)
    i = n-h
    assert n % 2 == 0 and sum(x) == n and n <= 2*r+h+4
    assert all(sum(x[:j]) >= j for j in range(n))
    assert sector(x, i % 2) and x[i] == 1
    for _ in range(2*r+1):
        x = inverse(x)
        assert x[i] == 0
    x = inverse(x)
    assert x[i] == h and sum(x[:i]) == i


def cycles(n):
    seen = set()
    for x in states(n):
        if x in seen or not (sector(x, 0) or sector(x, 1)):
            continue
        rows = [x]
        y = sweep(x)
        while y != x:
            rows.append(y)
            y = sweep(y)
        seen.update(rows)
        yield rows[::-1]


def check_cycle(rows, counts):
    p = len(rows)
    counts["cycles"] += 1
    counts["rows"] += p
    for i in range(1, len(rows[0])):
        for t, x in enumerate(rows):
            if not x[i] or rows[(t+1) % p][i]:
                continue
            k = 1
            while not rows[(t+k+1) % p][i]:
                k += 1
            birth = rows[(t+k+1) % p]
            if sum(birth[:i]) != i:
                continue
            r, h = k//2, birth[i]
            assert k % 2 and allowed(r, h)
            counts["gaps"] += 1
            for s in range(r+1):
                j = i-s
                assert j > 0
                y = rows[(t+k+1-s) % p]
                assert y[j] == h+s and sum(y[:j]) == j
                m = k-2*s
                hits = [u for u in range(2, m) if rows[(t+s+u) % p][j-1]]
                assert all(5 <= u <= m-4 and u % 2 for u in hits)
                if m-4 in hits:
                    assert (h+s) % 2 and m-6 in hits
                if m == 11 and (h+s) % 2:
                    assert hits == [5, 7]
                    counts["forced_pairs"] += 1
                if hits:
                    counts["branches"] += 1
                    break
            else:
                a = i-r-1
                assert (h+r) % 2 and sum(x[:a]) == a
                assert x[a:i] == (h,)+(1,)*r
                assert not a or all(not rows[(t+u) % p][a-1] for u in range(r+1))
                counts["full_descents"] += 1


if __name__ == "__main__":
    total = 0
    for r in range(65):
        for h in range(1, 17):
            if allowed(r, h):
                verify_witness(r, h)
                total += 1
    print("Constructed", total)
    counts = Counter()
    for n in range(2, 13, 2):
        for rows in cycles(n):
            check_cycle(rows, counts)
    print("Alternating through 12", dict(counts))
