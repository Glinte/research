"""Check packed flux recovery and the strip update in rank-spread-edges.md."""

from snaperz import sweep


def lap(n):
    root = (n,)+(0,)*(n-1)
    rows = [root]
    current = sweep(root)
    while current != root:
        rows.append(current)
        current = sweep(current)
    return rows[:1]+rows[:0:-1]


def recover(mask, n, t, count, mass):
    """Emit count fluxes from the two readings of one periodic edge mask."""
    p = len(mask)
    cursor = t+n-mass
    limit = t+count+n
    for u in range(t, t+count):
        if mask[u % p]:
            yield -1
        else:
            assert cursor <= limit and mask[-cursor % p] == 0
            start = cursor
            cursor += 1
            while cursor <= limit and mask[-cursor % p]:
                cursor += 1
            assert cursor <= limit
            yield cursor-start-1


def update(row, left_flux, right_mask):
    """One inverse tick of a strip with only a flux and a collision bit."""
    result = []
    for i, x in enumerate(row):
        collision = bool(x and row[i+1]) if i+1 < len(row) else right_mask
        right_flux = -1 if collision else max(0, x-1)
        result.append(x+left_flux-right_flux)
        left_flux = right_flux
    return tuple(result)


def check(n):
    rows = lap(n)
    p = len(rows)
    masks = [bytes(int(i > 0 and i < n and row[i-1] > 0 and row[i] > 0)
                   for row in rows) for i in range(n+1)]
    for left, mask in enumerate(masks):
        mass = [sum(row[:left]) for row in rows]
        flux = [v-mass[(t+1) % p] for t, v in enumerate(mass)]
        # First use one reflected cursor through two seams. Then restart
        # at every possible tick with exactly the current prefix mass.
        assert list(recover(mask, n, 0, 2*p, mass[0])) == 2*flux
        for t, row in enumerate(rows):
            assert list(recover(mask, n, t, 1, mass[t])) == [flux[t]]
            for right in range(left+1, n+1):
                expected = rows[(t+1) % p][left:right]
                assert update(row[left:right], flux[t], masks[right][t]) == expected
    return p*n*(n+1)//2


if __name__ == "__main__":
    print("Strip transitions:", sum(check(n) for n in range(1, 25)))
