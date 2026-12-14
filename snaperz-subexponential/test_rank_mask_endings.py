"""Endpoint replay checked against packed inverse laps."""

from rank_mask_diagonals import preceding
from rank_mask_endings import end_words, replay
from rank_strip_entropy import collisions
from test_rank_block_mass import lap


def test_endpoint_diagonal():
    nonzero = 0
    for n in range(6, 20):
        rows = lap(n)
        masks = list(map(collisions, rows))
        for edge in range(4, n):
            for b in range(min(3, edge-3)):
                codes = end_words(rows, edge, b, n)
                for t, (row, code) in enumerate(zip(rows, codes)):
                    u = -t-n+sum(row[:edge])
                    d = -1
                    if (not (masks[t] >> edge) & 1 and
                            all(preceding(masks, edge+j, u-j) for j in range(-b, 0))):
                        while preceding(masks, edge+d+1, u-d-1):
                            d += 1
                    assert code == (d+1 if d >= b else 0)
                    nonzero += bool(code and b)
    assert nonzero


def test_replay_strips():
    for n in range(7, 18):
        rows = lap(n)
        masks = list(map(collisions, rows))
        supp = [sum((x > 0) << j for j, x in enumerate(row)) for row in rows]
        margin = 2*n+3
        start = -len(rows)//3
        stop = start+len(rows)
        first = rows[start]
        for edge in range(4, n):
            for b in range(min(3, edge-3, n-edge)):
                take = ((1 << (2*b+5))-1) << (edge-b-3)
                seen = [masks[i % len(rows)] & take
                        for i in range(start-margin, stop+margin)]
                end = supp[(stop+margin-2) % len(rows)]
                end &= ((1 << (2*b+2))-1) << (edge-b-1)
                for r in sorted({min(n, edge+b+2), n}):
                    limit = r-edge-1
                    codes = end_words(rows, edge, b, limit)
                    right = [(masks[i] >> r) & 1 for i in range(start, stop)]
                    output = replay(first[edge:r], edge, b, limit, seen, end,
                                    codes[start:] + codes[:start], right)
                    strip = ((1 << (r-edge+1))-1) << edge
                    assert output == [masks[i] & strip for i in range(start, stop)]


def test_zero_codes_can_change_support():
    # On a known incoming path, omitting a nearby death can make it
    # appear to exit the strip. Look for an error using only real rows.
    n, b = 21, 1
    rows = lap(n)
    masks = list(map(collisions, rows))
    margin = 2*n+3
    for edge in range(5, n-2):
        take = ((1 << (2*b+5))-1) << (edge-b-3)
        terminal = sum((x > 0) << j for j, x in enumerate(rows[margin-2]))
        terminal &= ((1 << (2*b+2))-1) << (edge-b-1)
        seen = [x & take for x in masks[-margin:]+masks+masks[:margin]]
        codes = end_words(rows, edge, b, n)
        initial = rows[0][edge:]
        blank = [0]*len(rows)
        actual = replay(initial, edge, b, n, seen, terminal, codes, blank)
        assert actual == [m & (-1 << edge) for m in masks]
        if actual != replay(initial, edge, b, n, seen, terminal, blank, blank):
            return
    raise AssertionError("no influential endpoints found")
