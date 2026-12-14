"""Check the rank of each reflected zero directly against the packed lap."""

from itertools import accumulate

from crossing_duality import retiming_word
from snaperz import sweep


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
        assert least <= (n+1)//2 if j == 1 else least <= n-j+1
        assert least <= n-1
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
        yield t+n-b, support, flux, least, len(candidates)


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
    masks = []
    for j in range(1, n):
        m = [collision(x, j) for x in inverse]
        r = [collision(x, j) for x in reflected]
        assert all(r[t+n] == m[-(t+n) % p] for t in range(p))
        masks.append(edge(n, j, m, r))
    worst = maximum = count = 0
    location = None
    for j, data in enumerate(masks, start=1):
        for t, (prefix, support, flux, modulus, zeros) in enumerate(data):
            x = inverse[t]
            assert prefix - mass[t] == x[j-1]
            mass[t] = prefix
            assert prefix == sum(x[:j]) and support == bool(x[j])
            assert flux == prefix - sum(inverse[(t+1) % p][:j])
            if t < p:
                count += 1
                maximum = max(maximum, zeros)
                if modulus > worst:
                    worst = modulus
                    location = j, t
    assert all(n - u == x[-1] for u, x in zip(mass, inverse, strict=True))
    return p, count, worst, maximum, location


if __name__ == "__main__":
    total = 0
    print("width period edge_ticks least_modulus max_candidates first_worst_edge_time")
    for width in range(1, 26):
        result = check(width)
        total += result[1]
        print(width, *result)
    print("Total edge ticks", total)
