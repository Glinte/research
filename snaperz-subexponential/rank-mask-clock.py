"""Check the rank of each reflected zero directly against the packed lap."""

from itertools import accumulate
from math import factorial

from crossing_duality import retiming_word
from snaperz import catalan_number, sweep


def lap(n):
    x = (n,) + (0,) * (n-1)
    rows = [x]
    while (x := sweep(x)) != rows[0]:
        rows.append(x)
    return rows


def collision(x, j):
    return int(x[j-1] > 0 and x[j] > 0)


def readings(bits):
    """At each tick count earlier zeros, completed one-runs and trailing zeros."""
    zeros = list(accumulate((1-v for v in bits), initial=0))
    drops = list(accumulate(int(a and not b) for a, b in zip([0]+bits, bits)))
    trailing = []
    tail = 0
    for v in bits:
        tail = 0 if v else tail + 1
        trailing.append(tail)
    return zeros, drops, trailing


def capped(x, j):
    return tuple(min(x[i], j+1-i) for i in range(j+1))


def before_collision(u):
    """A closed truncated prefix until the next collision at its last edge."""
    j = len(u)-1
    assert not collision(u, j)
    v = []
    for i, pile in enumerate(u):
        left = u[i-1] if i else 0
        right = u[i+1] if i < j else 0
        if pile:
            v.append(1 - bool(left) + pile * bool(right))
        else:
            v.append(max(0, left-1))
    return capped(v, j)


def check_gaps(rows, j, m):
    """Read the whole cyclic gap straddling the root too."""
    hit = m.index(1)
    p = len(rows)-1
    limit = {1: 2, 2: 5}.get(j, factorial(j+2))
    seen = set()
    for i in range(hit+1, hit+p+1):
        t = i % p
        if m[t]:
            assert len(seen) < limit
            seen.clear()
        else:
            state = capped(rows[t], j)
            assert state not in seen
            seen.add(state)
            assert before_collision(state) == capped(rows[t+1], j)
    return limit


def check_left(inverse, j, m, t, b, earlier, catalan):
    """Trace earlier noncollisions back to the first matched reflected zero."""
    n = len(inverse[0])
    d = n-earlier
    c = used = 0
    seen = set()
    supports = {}
    for u in range(t-1, -1, -1):
        if used == earlier:
            break
        if m[u]:
            c += 1
            continue
        row = inverse[u]
        prefix = row[:j]
        mass = sum(prefix)
        assert t <= u+n-mass < b
        assert j <= mass <= d-c
        assert (c, prefix) not in seen
        seen.add((c, prefix))
        assert supports.setdefault((c, mass), bool(row[j])) == bool(row[j])
        used += 1
    assert used == earlier
    assert earlier <= sum((d-h+1)*catalan[h] for h in range(j, d+1))


def check_right(reflected, j, r, t, b):
    """Check mass control and the two triangular bounds in reverse order."""
    n = len(reflected[0])
    end = t+n-j
    later = r[b+1:end+1].count(0)
    d = n-later
    high = j*(j+1)//2
    ones = sum(r[b+1:end+1])
    assert sum(reflected[b][:j]) >= t+n-b
    assert ones == t+n-b-j-later <= d-j
    if n-2*d > high:
        assert later <= (d+1)*j*j
    if later+j > high:
        assert later <= (ones+1)*j*j
    assert later < high

    start = reflected[end]
    marks = {i: i for i in range(j) if start[i]}
    elapsed = released = 0
    for u in range(end, b, -1):
        x, y = reflected[u], reflected[u-1]
        elapsed += 1-r[u]
        moved = {}
        for origin, i in marks.items():
            assert x[i] >= max(1, start[origin] - (i-origin))
            if not x[i+1]:
                assert y[i+1] == x[i]-1
                if i+1 == j:
                    released += y[j]
                    continue
                if not y[i+1]:
                    assert start[origin] <= j-origin
                    continue
                i += 1
            else:
                # Once the mark sees a hole, the approaching hole
                # persists while the mark waits, even on collisions.
                hole = next((h for h in range(i+2, j+1) if not x[h]), None)
                if hole is None:
                    assert r[u]
                else:
                    assert not y[hole-1]
            assert elapsed < (j-origin)*(j-origin+1)//2
            moved[origin] = i
        assert list(moved.values()) == sorted(set(moved.values()))
        marks = moved
    assert elapsed == later
    assert released >= sum(start[i] - (j-i) for i in range(j) if i not in marks)
    assert sum(reflected[b][:j]) <= sum(start[:j]) + ones - released

    # Also test the local high-mass condition, which can hold even when
    # the lower bound later+j on the entire window is too small.
    checked = 0
    empty = active = 0
    for u in range(end, b, -1):
        row = reflected[u]
        mass = sum(row[:j])
        assert mass >= later+j >= n-2*d
        if r[u] or mass <= high:
            empty = active = 0
        else:
            if not (empty or active):
                checked += 1
            if row[j]:
                active += 1
                assert not row[j-1] and active <= j*(j-1)//2
            else:
                empty += 1
                assert active == 0 and empty <= high
            assert active+empty <= j*j
    return int(later+j > high), checked


def edge(n, j, m, reflected):
    """Recover mass, support and flux using just mask readings."""
    mz, mr, mt = readings(m)
    nz, nr, nt = readings(reflected)
    for t, hit in enumerate(m):
        stop = t+n-j
        candidates = [i for i in range(t, stop+1) if not reflected[i]]
        b, = (i for i in candidates if (nz[i] - mz[t]) % (n+1) == 0)
        assert nz[b] == mz[t]
        # All candidate ranks are consecutive. Test every smaller modulus
        # against the exact threshold for uniqueness on this window.
        index = candidates.index(b)
        least = 1 + max(index, len(candidates)-1-index)
        assert all((sum((nz[i]-mz[t]) % q == 0 for i in candidates) == 1) == (q >= least)
                   for q in range(1, n+1))
        assert least <= n-2 if n >= 6 else least <= n-1
        support = hit or ((mr[t] ^ nr[b]) & 1)
        assert support == nr[b] - mr[t]
        assert support == (hit or mt[t] > nt[b])
        flux = -1
        if not hit:
            # Even a transfer reaching the last slot of the window can
            # be decoded without looking at the next zero.
            flux = 0
            while b+flux < stop and reflected[b+flux+1]:
                flux += 1
            assert not reflected[(b+flux+1) % (len(m)-1)]
        yield t+n-b, support, flux, least, len(candidates), index


def check(n):
    ordinary = lap(n)
    p = len(ordinary)
    inverse = ordinary[:1] + ordinary[:0:-1] + ordinary[:1]
    # The reflected ramp and one more letter per output supply the full
    # right margin. Check every prefix endpoint, including the return.
    reflected = [(n-i,) + (1,)*i + (0,)*(n-1-i) for i in range(n)]
    reflected.extend(retiming_word(x) for x in inverse[1:])
    for t, row in enumerate(reflected):
        assert row == ordinary[t % p]

    mass = [0] * (p+1)
    catalan = [catalan_number(i) for i in range(n+1)]
    worst = maximum = count = global_hits = local_hits = 0
    location = None
    for j in range(1, n):
        m = [collision(x, j) for x in inverse]
        r = [collision(x, j) for x in reflected]
        assert all(r[t+n] == m[-(t+n) % p] for t in range(p))
        limit = check_gaps(inverse, j, m)
        length = n-j+1
        for t, reading in enumerate(edge(n, j, m, r)):
            prefix, support, flux, modulus, zeros, earlier = reading
            assert modulus <= zeros <= length - length//limit
            x = inverse[t]
            assert prefix - mass[t] == x[j-1]
            mass[t] = prefix
            assert prefix == sum(x[:j]) and support == bool(x[j])
            assert flux == prefix - sum(inverse[(t+1) % p][:j])
            b = t+n-prefix
            check_left(inverse, j, m, t, b, earlier, catalan)
            high, local = check_right(reflected, j, r, t, b)
            if t < p:
                count += 1
                global_hits += high
                local_hits += local
                maximum = max(maximum, zeros)
                if modulus > worst:
                    worst = modulus
                    location = j, t
    assert all(n - u == x[-1] for u, x in zip(mass, inverse, strict=True))
    return p, count, worst, maximum, location, global_hits, local_hits


if __name__ == "__main__":
    total = whole = parts = 0
    print("width period edge_ticks least_modulus max_candidates first_worst_edge_time "
          "high_windows high_subruns")
    for width in range(1, 26):
        result = check(width)
        total += result[1]
        whole += result[-2]
        parts += result[-1]
        print(width, *result)
    print("Total edge ticks", total, "high windows", whole, "high subruns", parts)
