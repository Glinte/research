"""Two independent three-site strips in the width-35 packed trajectory."""

from itertools import product

from snaperz import sweep

WIDTH = 35
K = 32
SITE = 19
TWO = bytes((0, 2, 0))
ONES = bytes((0, 1, 1))
PHASE = ONES, TWO
LEVELS = (
    (35, 35, [(1, 100000, 201661)]),
    (32, 33, [(26591, 37400, 37633), (164030, 164270, 175072)]),
    (29, 31, [(26620, 34189, 37350), (37473, 37536, 37622),
              (164043, 164143, 164192), (164315, 168805, 175045)]),
)


def lap():
    x = bytes([WIDTH]+[0]*(WIDTH-1))
    rows = [x]
    for _ in range(LEVELS[0][2][0][-1]):
        x = bytes(sweep(x))
        rows.append(x)
    assert rows[-1] == rows[0]
    return rows


def collisions(rows, j):
    return bytes((int(j > 0 and bool(x[j-1]))+2*(j+1 < WIDTH and bool(x[j+1])))
                 if x[j] else 0 for x in rows)


def fresh(rows):
    word = collisions(rows, SITE)
    starts = {}
    for lo, _, hi in LEVELS[-1][2]:
        for t in range(lo, hi-K+2):
            block = word[t:t+K]
            if len(set(block)) > 1:
                starts.setdefault(block, t)
    for j in range(WIDTH):
        column = collisions(rows, j)
        for t in range(1, max(starts.values())+1):
            block = column[t:t+K]
            if block in starts and (t, j) < (starts[block], SITE):
                del starts[block]
    return set(starts.values())


def covers(rows, marked):
    previous = None
    for span, mass, nodes in LEVELS:
        all_prefixes = set()
        for i, (lo, cut, hi) in enumerate(nodes):
            if previous:
                first, mid, last = previous[i//2]
                if i % 2:
                    first = mid+1
                else:
                    last = mid
                assert first <= lo <= hi <= last
            counts = []
            for u, v in [(lo, cut), (cut+1, hi)]:
                visited = set()
                for t in range(u, v+1):
                    prefix = rows[t][:span]
                    assert len(rows[t]) == span or not rows[t][span]
                    assert sum(prefix) == mass
                    assert prefix not in all_prefixes
                    all_prefixes.add(prefix)
                    visited.update(j for j, x in enumerate(prefix) if x)
                assert visited == set(range(span))
                counts.append(sum(u <= t <= v-K+1 for t in marked))
            assert min(counts) >= 18
            print(lo, cut, hi, *counts)
        previous = nodes


def substitute(rows):
    observed = set()
    for lo, _, hi in LEVELS[-1][2]:
        key = tuple(PHASE.index(rows[lo][j:j+3]) ^ (lo & 1) for j in (29, 32))
        observed.add(key)
        for a, b in product((0, 1), repeat=2):
            previous = None
            for t in range(lo, hi+1):
                row = rows[t][:29]+PHASE[a ^ (t & 1)]+PHASE[b ^ (t & 1)]
                if (a, b) == key:
                    assert rows[t] == row
                    if not t % 2:
                        assert (row[31], row[34]) == (1-a, 1-b)
                assert sum(row) == WIDTH
                assert all(sum(row[:j]) >= j for j in range(30, WIDTH))
                if previous:
                    assert bytes(sweep(previous)) == row
                previous = row
        print(lo, hi, key)
    assert len(observed) == 4


if __name__ == "__main__":
    data = lap()
    covers(data, fresh(data))
    substitute(data)
