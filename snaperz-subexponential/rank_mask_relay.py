"""Follow the possible missing collision at births through successive waits."""

from collections import Counter

from rank_birth_positive import episodes
from test_rank_block_mass import lap


class CyclicMask(list):
    def __getitem__(self, t):
        return super().__getitem__(t % len(self))


def read(mask, previous, g, drop, wait):
    """Deduce the entry bit of a positive-wait run, or return None.

    Only the right mask, the current run and the preceding drop are needed.
    Read cyclically, using a possibly negative previous drop.
    """
    y = mask[g+1]
    if any(mask[t] != y for t in range(previous+1, g, 2)):
        # With no occupied successor the second successor stays unchanged.
        return True
    if any(mask[t] != y for t in range(previous+2, g+1, 2)):
        return False
    if not y:
        if wait == 1:
            return False if mask[drop+1] else None
        # The next right run starts at g+3. Find its last occupied tick.
        j = g+3
        while mask[j]:
            j += 2
        assert j < drop
        return mask[j+2]

    # The second successor remains occupied through e, its first discharge.
    e = g+2
    while mask[e]:
        e += 2
    assert e+2 <= drop
    if not mask[e+3]:
        return False
    if not mask[e+2]:
        assert not mask[previous]
        return True
    if not mask[previous]:
        return False
    return None


def audit(rows, site):
    """Check all the deductions, including the unresolved chains, on one lap."""
    terms = episodes(rows, site)
    p = len(rows)
    # Pad the exterior at n.
    mask = [bool(site+3 < len(x) and x[site+2] and x[site+3]) for x in rows]
    mask = CyclicMask(mask)
    bits = [bool(rows[t+1][site+1]) for t, _, _, _ in terms]
    waits = [d-t-b for t, d, _, b in terms]
    found = []
    counts = Counter()
    for i, (t, d, h, _) in enumerate(terms):
        previous = terms[i-1][1] - (p if i == 0 else 0)
        if waits[i]:
            bit = read(mask, previous, t+1, d, waits[i])
            assert bit is None or bit == bits[i]
            found.append(bit)
        else:
            assert bits[i] == (d > t+1)
            found.append(bits[i])
        if waits[i] == 1:
            assert bits[i] == bits[(i+1) % len(terms)]

    for i, (t, d, h, _) in enumerate(terms):
        j = (i+1) % len(terms)
        if waits[i] or (t-terms[i-1][1]) % p < 3 or not waits[j]:
            continue
        counts["old"] += 1
        while found[j] is None and waits[j] == 1:
            j = (j+1) % len(terms)
        assert bits[j] == (h > 1)
        if found[j] is None:
            assert waits[j] >= 3
            k = i
            while k != j:
                start = terms[k][1]
                k = (k+1) % len(terms)
                end = terms[k][0]+2
                assert all(mask[r] for r in range(start, end+1+p*(end <= start)))
            counts["open", bits[j]] += 1
    return counts


def measure(n):
    rows = lap(n)
    out = Counter()
    for l in range(1, n-2):
        out.update(audit(rows, l))
    return out


if __name__ == "__main__":
    import sys

    for arg in sys.argv[1:]:
        print(arg, measure(int(arg)), flush=True)
