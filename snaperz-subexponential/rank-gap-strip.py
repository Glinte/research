"""Finite checks for the open gap-test strips in rank-gap-strip.md."""

from itertools import pairwise, product
from pathlib import Path
from runpy import run_path

from local_history_words import Words
from rank_disjoint import Disjoint
from rank_visible import Verify, _Left, _links, _Right

base = run_path(str(Path(__file__).with_name("rank-positive-strip.py")))
Column, episodes = base["Column"], base["episodes"]
LENGTH, SITES = base["LENGTH"], base["SITES"]
LEGAL = ((0, 0), (1, 0), (0, 1))


def center(hidden, transfer):
    assert (hidden, transfer) in LEGAL
    word = base["center"](0, 0).right[33:90]
    if transfer:
        word = []
        for size in (5, 7, 7, 5):
            word.extend([0, 1, 1, 1, 0, 1, 0] + [1]*size + [0, 1])
        word = word[:-3]
    assert len(word) == 57
    runs = [(33, 2, word)]
    if hidden:
        runs.extend([(33, 1, []), (37, 1, [])])
    runs.append((33 if hidden else 105, 2, word[::-1]))

    d, x, left, right = [], [], [], []
    for gap, b, v in runs:
        hits = v + [1]*(b-1) + [0]
        d.extend([2]*gap)
        x.extend([0]*gap)
        left.extend([1] + [0]*(gap-2) + [1])
        right.extend([hits[0]]*gap)
        value, height = b, 2-b
        for t, u in enumerate(hits):
            bit = int(t >= len(v))
            d.append(height)
            x.append(value)
            left.append(bit)
            right.append(u)
            value = 1-bit + value*u
            height += bit
        assert value == 0 and height == 2
    assert len(d) == LENGTH
    return Column(d, x, left, right)


def successor(c):
    left = c.support()
    right, x = [-1]*LENGTH, [0]*LENGTH
    for start, end in episodes(c.right):
        hit = next(t for t in range(start, end) if left[t % LENGTH])
        pattern = (0, 1, 0, 1, 1, 1) if hit-start == 105 else (0, 1, 1, 1, 0, 1)
        value = c.pile[start-1]-1
        for t in range(start, end):
            i = t % LENGTH
            x[i] = value
            right[i] = pattern[(t-start) % 6] if t < hit else int(t < end-1)
            value = 1-left[i] + value*right[i]
        assert not value
    start = c.right.index(1)
    for t in range(start-1, start-LENGTH, -1):
        if right[t] < 0:
            right[t] = right[t+1]
    return Column(c.outgoing(), x, left, right)


def strip(hidden, transfer):
    data = {0: center(hidden, transfer)}
    for r in range(-1, -7, -1):
        data[r] = base["predecessor"](data[r+1])
    for r in range(1, 5):
        data[r] = successor(data[r-1])
    return data


def check_legal(pieces):
    for r, count in zip(SITES, (2, 2, 2, 2, 2, 2, 0, 0, 11, 12, 12), strict=True):
        prefix = base["discharges"](pieces[0, 0][r])[:count]
        for data in pieces.values():
            records = base["discharges"](data[r])
            assert any(after for _, after, _, _, _ in records)
            reflected = [(b, a, g, q, p) for a, b, g, p, q in reversed(records)]
            assert prefix == records[:count] and reflected == records[count:] + prefix
    for key, other in product(pieces, repeat=2):
        a, b = pieces[key], pieces[other]
        base["check_reflection"](a, b)
        previous = None
        for r in SITES:
            c = a[r].join(b[r])
            base["check_column"](r, c, previous)
            previous = c
            timing = base["discharges"]
            assert timing(c) == timing(a[r]) + timing(b[r])
            if r < 0 and key[0] == other[0] or r > 1 and key[1] == other[1]:
                assert a[r] == b[r]
            if r == 1 and key[1] == other[1]:
                assert a[r].pile == b[r].pile and ticks(a[r]) == ticks(b[r])
                assert a[r].right == b[r].right
        if key[0] == other[0]:
            assert a[0].surplus == b[0].surplus and a[0].left == b[0].left
            assert a[0].support() == b[0].support()
        if key[1] == other[1]:
            assert a[0].outgoing() == b[0].outgoing() and a[0].right == b[0].right
    for data in pieces.values():
        c = data[-6]
        assert c.pile[27:32] == [8, 1, 1, 0, 2]
        assert c.left[27:30] == [0, 1, 1] and c.surplus[28] == 0


def ticks(c):
    s = c.support()
    return [(v, int(nxt > 0), v*left, int(not v and nxt > 1))
            for v, left, nxt in zip(s, c.left, c.pile[1:] + c.pile[:1], strict=True)]


def center_lists(c):
    births, transfers, ends = [], [], []
    assert c.pile[0] == 0
    for start, end in episodes(c.pile):
        h = c.pile[start]
        drops = [t for t in range(start, end) if not c.right[t]]
        visible = int(h > 1 or end > start+1)
        a = end-start-sum(c.left[start:end])
        assert (a, h) == ((57, 2) if visible else (0, 1))
        assert (len(drops) > 1) == bool(visible)
        births.append(h)
        ends.append((a, h, visible))
        if visible:
            transfers.extend((c.pile[t]-1, int(i == 0), int(t == end-1))
                             for i, t in enumerate(drops))
    return births, transfers, ends


def check_proposal(pieces, keys):
    """Run the center comparisons on independent left and right proposals."""
    first, second = keys
    preceding, left = [pieces[first[0], 0][r].join(pieces[second[0], 0][r])
                       for r in (-1, 0)]
    right, following = [pieces[0, first[1]][r].join(pieces[0, second[1]][r])
                        for r in (0, 1)]
    w = Words()
    check = Verify(w, 64)
    while check.scale < 32:
        check.refine()
    tape = w.build(ticks(left))
    end, a = check.incoming(tape, _Left())
    links = check.image(w.build(ticks(following) + [(0, 0, 0, 0)]), _links, pairs=True)
    trail, c = check.outgoing(links, _Right())
    assert not end.s and not trail.active
    check.same(a.visible, c.visible)
    check.same(a.drops, c.drops)
    births, _, ends = center_lists(left)
    _, transfers, _ = center_lists(right)
    assert births == [x-1 for x, u in zip(preceding.pile, preceding.right, strict=True)
                      if x > 1 and not u]
    q = check.amounts(w.build(transfers))[1]
    d = check.episodes(w.build(ends))[1]
    check.same(q.sent, w.build([following.pile[t] for t, _ in episodes(following.pile)]))
    check.same(a.big, w.build([int(h > 1) for h in births]))
    check.same(q.labels, c.labels)
    check.same(q.interior, c.interior)
    check.same(d.tags, a.tags)
    check.same(d.amounts, w.build(births))
    check.same(d.absence, check.totals(a.lengths)[0])
    check.same(d.reflected, check.totals(q.weights)[0])
    assert check.last_check(a, c, q, d)

    gaps = w.join(a.gaps, w.letter(end.hidden))
    check.same(gaps, w.build([0, first[0], 0, second[0], 0]))
    check.same(c.sends, w.build([first[1], 0, second[1], 0]))
    legal = all(not (x and y) for x, y in keys)
    assert check.gap_check(gaps, tape, c, q) == legal
    check.gaps.certify = lambda *args: None
    assert check.gap_check(gaps, tape, c, q) == legal

    # Compare the real center and next-site updates, including rejected proposals.
    actual = [1+y-x for x, y in zip(left.surplus, right.outgoing(), strict=True)]
    assert min(actual) >= 0 and [int(x > 0) for x in actual] == left.support()
    conflicts = {i*LENGTH+t for i, (x, y) in enumerate(keys) if x and y
                 for t in (125, 163)}
    for t, x in enumerate(actual):
        j = (t+1) % len(actual)
        if x:
            assert 1-left.left[t]+x*right.right[t]-actual[j] == int(t in conflicts)
        else:
            assert actual[j] == max(0, preceding.pile[t]-1)
        y = following.pile[t]
        expected = 1-int(x > 0)+y*following.right[t] if y else max(0, x-1)
        assert following.pile[j]-expected == int(t in conflicts)


def check_scale(k):
    """Build the two legal palindromes separately, inserting a zero after each bit."""
    w = Words()
    limit = 2**k
    r = 2*limit
    p, q = limit**4+1, limit**4+3

    def repeat(word, count):
        x = 0
        while count:
            if count % 2:
                x = w.join(x, word)
            word = w.join(word, word)
            count //= 2
        return x

    def plane(bit, period):
        def segment(reverse):
            payload = ([1-bit]*r + [bit]*r)*r

            def block(mark):
                letters = payload + [mark*(1-bit), mark*bit]
                if reverse:
                    letters.reverse()
                return w.build(v for letter in letters for v in (letter, 0))

            run = repeat(block(0), period-1)
            cycle = w.join(run, block(1)) if reverse else w.join(block(1), run)
            return repeat(cycle, p*q//period)

        return w.join(segment(False), segment(True))

    x, y = plane(0, p), plane(1, q)
    n = w.size[x]
    assert n == w.size[y] == 4*p*q*(2*r*r+2)
    for filtered in (False, True):
        scan = Disjoint(w, limit)
        words = [w.slice(z, 0, n-1) if filtered else w.join(w.letter(0), z)
                 for z in (x, y)]
        assert scan.certify(*words) is None
        print("gap entries", w.size[words[0]], "scale", limit, "splits", scan.splits)


def check_packed():
    """Two genuine packed gaps with the same flanking lengths and discharge counts."""
    splices = run_path(str(Path(__file__).with_name("rank-visible-splice.py")))
    rows = splices["lap"](42)
    j = 25
    visits = splices["visible"](rows, j)
    by_drop = {x.drop: (x, y) for x, y in pairwise(visits)}
    for t, hidden in ((147355, True), (145335, False)):
        x, y = by_drop[t]
        assert x[2:] == (3, 4, 2, 2) and y[2:] == (3, 2, 4, 2)
        assert sum(rows[t+1][:j]) == 34
        assert splices["gap"](rows, j, x, y) == (9, hidden, not hidden)
    records = {record.start: (key, record) for key, record in splices["records"](rows, j)}
    key, left = records[147356]
    other, right = records[145336]
    assert key == other
    assert splices["check"](rows, j, key, left, right) == (False, True)
    assert splices["check"](rows, j, key, right, left) == (True, True)
    visit = next(v for v in splices["visible"](rows, j+1) if v.birth == 145336)
    assert visit[2:5] == (9, 2, 2)


if __name__ == "__main__":
    pieces = {key: strip(*key) for key in LEGAL}
    check_legal(pieces)
    for keys in product(product(range(2), repeat=2), repeat=2):
        check_proposal(pieces, keys)
    print("9 legal joins and reflections, 16 proposals on both gap tests passed")
    for k in (2, 3):
        check_scale(k)
    check_packed()
    print("Width 42 packed gap contrast passed")
