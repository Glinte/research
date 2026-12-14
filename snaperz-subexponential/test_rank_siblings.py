"""Duration and sibling tapes compared with full rank excursions."""

from rank_history import (
    BLANK,
    FAR,
    NESTED,
    OUTER,
    VISIT,
    D,
    RankHistories,
    U,
    Verify,
    Visit,
    Words,
    sweep,
)
from rank_siblings import letters
from snaperz import reference_count
from test_rank_history import trace


def projected(n, steps):
    path, records = trace(n, steps, "blanks")
    for key, word in list(records.items()):
        if len(key) == 2:
            continue
        i, j, _ = key
        del records[key]
        records[i, j, "duration"] = [VISIT if a == BLANK else a for a in word]
        siblings = []
        active = False
        for t, c in enumerate(word):
            if c in (OUTER, NESTED):
                active = False
            elif c == BLANK:
                if word[t-1] == VISIT:
                    siblings.append(U)
                    active = True
                siblings.append(BLANK)
            elif t+1 < len(word) and word[t+1] in (OUTER, NESTED) and active:
                siblings.append(D)
        # Only the last departure at j can still be open. An intervening
        # excursion with a tied follower leaves no mark on this tape.
        last = records[i, j][-1]
        unfinished = last.move == U and last.right and path[-1][i] < j
        if active and word[-1] == VISIT and not unfinished:
            siblings.append(D)
        if siblings:
            records[i, j-1, "siblings"] = siblings
    return path, records


def test_mapping_and_discovery():
    for n in range(2, 17):
        expected = reference_count(n)
        path, truth = projected(n, expected["period"]-1)
        actual = {}
        for row in path[:-1]:
            for key, value in letters(sweep(row)[1]).items():
                actual.setdefault(key, []).append(value)
        assert actual == truth
        if n in (2, 8, 13, 16):
            h = RankHistories()
            assert h.packed(n, gaps="siblings") == expected
            assert h.histories.keys() == truth.keys()
            for key, word in truth.items():
                assert h.words.equal(h.histories[key].data, h.words.build(word))
    assert h.work.longest > 1


def test_prefixes():
    n, steps = 16, 286
    path, records = projected(n, steps)
    w = Words()
    offers = {key: w.build(s) for key, s in records.items()}
    verify = Verify(w, gaps="siblings")
    for t, target in enumerate(path):
        frame = verify.prefix(n, offers, t)
        assert frame and frame.positions == target
        if t % 17 == 0:
            rest = {k: w.slice(v, frame.counts.get(k, 0), w.size[v])
                    for k, v in offers.items()}
            past = {k: w.slice(offers[k], 0, l) for k, l in frame.counts.items()}
            trial = verify.prefix(n, rest, steps-t, past=past, positions=target)
            assert trial and trial.positions == path[-1]


def test_corruptions():
    n, steps = 13, 128
    _, records = projected(n, steps)
    w = Words()
    offers = {key: w.build(s) for key, s in records.items()}
    verify = Verify(w, gaps="siblings")
    assert verify.prefix(n, offers, steps)
    seen = set()
    for key, word in records.items():
        if len(key) < 3:
            continue
        assert verify.prefix(n, {**offers, key: w.build(word[:-1])}, steps) is None
        alphabet = (U, BLANK, D) if key[-1] == "siblings" else (OUTER, NESTED, VISIT)
        for t in {0, len(word)//2, len(word)-1}:
            seen.add((key[-1], word[t]))
            for c in alphabet:
                if c != word[t]:
                    bad = w.build(word[:t]+[c]+word[t+1:])
                    assert verify.prefix(n, {**offers, key: bad}, steps) is None
    assert len(seen) == 6


def test_long_compressed_prefix():
    n = 8
    period = reference_count(n)["period"]
    path, records = projected(n, period)
    w = Words()
    verify = Verify(w, gaps="siblings")
    offers = {key: w.build(s) for key, s in records.items()}
    for _ in range(41):
        offers = {key: w.join(x, x) for key, x in offers.items()}
    for skip in (0, 1, 7):
        frame = verify.prefix(n, offers, (period << 41)-skip, False)
        assert frame and frame.positions == path[-1-skip]
    assert verify.prefix(n, offers, period << 41) is None


def test_sibling_boundary_cannot_bisect_child():
    from level_history import Check
    from rank_siblings import Siblings

    w = Words()
    verify = Siblings(w, blanks=True)
    # Both parents have one two-tick child. Moving one blank across
    # the separator changes the claimed durations from 4,4 to 3,5,
    # while preserving both projections, all moves and the total.
    data = {
        (3, 0): w.build([Visit(D, FAR, 0)]*2),
        (3, 1): w.build(Visit(m, FAR, 0) for m in (U, D, U, D)),
        (3, 2): w.build(Visit(U, 1, 0) for _ in range(2)),
    }

    def try_tapes(children, times):
        offers = {
            (3, 1, "duration"): w.build([NESTED, VISIT]*2),
            (3, 1, "siblings"): w.build(children),
            (3, 2, "duration"): w.build(times),
        }
        return verify.read(5, data.copy(), {}, offers, Check(w).image)

    assert try_tapes([U, BLANK, D]*2, [OUTER, VISIT, VISIT, VISIT]*2)
    assert try_tapes([U, D, BLANK, U, BLANK, D], [OUTER, VISIT, VISIT, OUTER]+[VISIT]*4) is None
