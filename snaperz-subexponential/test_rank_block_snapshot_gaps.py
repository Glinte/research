"""Verify the two 47-section choices in rank-block-snapshot-gaps.md."""

from collections import deque

from rank_section_root import PERIOD, WIDTH, advance, connector, continuation


STEADY = (18,) + (0,) * 16 + (451,) + (467,) * 45


def test_warmup():
    x, _ = deque(connector(), maxlen=1).pop()
    rows = continuation(x, (2,) * 64, [(1,) * 435] * 63, 2)
    for t in range(64 * PERIOD):
        x, _ = next(rows)
        if t >= PERIOD:
            assert x[0] <= 18
            assert (not any(x[1:17])) == (t % PERIOD == 0)
    assert next(rows)[0] == STEADY


def test_independent_bits():
    assert len(STEADY) == WIDTH
    for bit in (0, 1):
        x = STEADY
        for j in range(1, 48):
            marks = {452}
            if bit and j == 1:
                marks.add(116)
            for t in range(PERIOD):
                assert x[0] <= 18
                assert (not any(x[1:17])) == (t == 0)
                x = advance(x, t + WIDTH - 17 not in marks)
            expected = list(STEADY)
            if bit:
                for site, deficit in ((16 + j, 102), (17 + j, 366)):
                    if site < WIDTH:
                        expected[site] -= deficit
            assert x == tuple(expected)
        assert x == STEADY
