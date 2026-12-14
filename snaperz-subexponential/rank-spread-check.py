"""Check the two strip arguments and a width-37 example in rank-spread-pairs.md."""

from itertools import islice, pairwise

from rank_cover import contacts
from rank_gap_escape import mirror
from rank_window_arcs import packed
from snaperz import sweep


def strips(n):
    rows = [tuple(row.count(j) for j in range(n)) for row in packed(n)]
    seen = set()
    for start in range(len(rows)):
        first = [None]*n
        last = [None]*n
        for t in range(start, len(rows)):
            for j, mass in enumerate(rows[t]):
                if mass:
                    if first[j] is None:
                        first[j] = t
                    last[j] = t
            # Include every pair of sites with a strictly positive open
            # interval between their last and first visits.
            for x, left in enumerate(last):
                if left is None:
                    continue
                for y, right in enumerate(first):
                    if right is None or right <= left+1:
                        continue
                    key = x, y, left, right
                    if key in seen:
                        continue
                    seen.add(key)
                    low, high = sorted((x, y))
                    pieces = [row[low+1:high] for row in rows[left+1:right]]
                    assert all(sweep(a) == b for a, b in pairwise(pieces))
                    assert len(set(pieces)) == right-left-1
                    mass = sum(pieces[0])
                    width = len(pieces[0])
                    assert len(pieces) <= 4**max(mass, width)
                    if x < y:
                        # The isolated strip first pushes at the next output.
                        assert sweep(pieces[-1]+(0,))[-1] > 0
                    else:
                        # The empty higher endpoint first receives in reverse.
                        assert pieces[0][-1] > 1
    return sum(x < y for x, y, *_ in seen), sum(x > y for x, y, *_ in seen)


def representatives(rows, site, k, start):
    """Deduplicate only words of interest, testing against every earlier occurrence."""
    words = list(map(bytes, zip(*map(mirror, rows))))
    candidates = {}
    for t in range(len(rows)-k, start-1, -1):
        block = words[site][t:t+k]
        if len(set(block)) > 1:
            candidates[block] = t
    for j, word in enumerate(words):
        for t in range(len(rows)-k+1):
            block = word[t:t+k]
            if block in candidates and (t, j) < (candidates[block], site):
                del candidates[block]
    return set(candidates.values())


def witness():
    # Coordinates are output indices starting at zero, intervals half open.
    n, d, site, k = 37, 4, 20, 32
    start, stop = 86016, 118784
    times, length = (86016, 94208, 110592), 4096
    rows = list(islice(packed(n), stop))
    marked = representatives(rows, site, k, start)
    count = len(marked)
    assert count == 10619 and count >= 4**d*k and stop-start >= 8**d
    assert stop-start <= length*2**d

    def covers(low, high, width, span):
        hits = 0
        used = set()
        for row in rows[low:high]:
            hits |= contacts(row)
            used.update(row[:width])
        assert hits & ((1 << (width+1))-1) == (1 << width)-2
        assert used == set(range(span))

    covers(start, stop, n, n)
    previous = start
    prefixes = set()
    for low in times:
        high = low+2*length
        assert previous <= low and high <= stop
        previous = high
        counts = []
        for s in (low, low+length):
            covers(s, s+length, 34, 33)
            counts.append(sum(s <= t <= s+length-k for t in marked))
            assert counts[-1]*2**d >= count
        for row in rows[low:high]:
            prefix = row[:34]
            assert prefix not in prefixes
            prefixes.add(prefix)
        suffix = [row[34:] for row in rows[low:high]]
        assert len(set(suffix[:5])) == 5 and suffix[5:] == suffix[:-5]
        print(low, *counts, suffix[0])


if __name__ == "__main__":
    totals = [strips(n) for n in range(2, 15)]
    print("Forward and reverse bridges", *map(sum, zip(*totals)))
    witness()
