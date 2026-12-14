"""Verify the program, the section joins and the reflected steady state."""

from collections import deque
from itertools import accumulate

from rank_section_root import (
    JOIN,
    PERIOD,
    WIDTH,
    advance,
    check_reflection,
    connector,
    continuation,
    lower_test,
)


def check_native(t, x, right):
    if not t % 2:
        assert x[0] % 2 == 0
    for i in range(2 - t % 2, WIDTH, 2):
        a, b = x[i - 1], x[i]
        assert (a == 0 and not b % 2) or (a % 2 and b % 2)
    if (t + WIDTH) % 2 == 0 and x[-1]:
        assert right and x[-1] % 2
    if (t + WIDTH) % 2:
        assert sum(x) % 2 == 0


def test_connector():
    for t, (x, right) in enumerate(connector()):
        check_native(t, x, right)
        if t < WIDTH:
            assert x[t] == 65536 - t and sum(x) == 65536
        if t == WIDTH:
            assert sum(x) == WIDTH
        if t:
            assert x[0] < 65536
    assert t == JOIN
    assert x[:17] == (20,) + (0,) * 16
    assert min(x[17:]) >= 3 and max(x[17:]) == 105 and right


def block(zeros):
    return tuple(int(i not in zeros) for i in range(435))


def check_loop(start, step, excesses, blocks):
    rows = continuation(start, excesses, blocks, step)
    for t in range(PERIOD):
        x, right = next(rows)
        if step == 2:
            check_native(t, x, right)
    for j, bits in enumerate(blocks):
        observed = []
        for t in range(466 + excesses[j + 1]):
            x, right = next(rows)
            if not t:
                assert x[:17] == (16 + excesses[j],) + (0,) * 16
            if step == 2:
                check_native(t, x, right)
            if 16 <= t < 451:
                observed.append(int(x[16] and x[17] > 0))
        assert tuple(observed) == bits
    tail = list(deque(rows, maxlen=2 * PERIOD))
    assert tail[:PERIOD] == tail[PERIOD:]
    assert tail[0][0] == (18,) + (0,) * 16 + (451,) + (467,) * (WIDTH - 18)
    assert advance(*tail[-1]) == tail[0][0]
    for t, (x, right) in enumerate(tail[:PERIOD]):
        assert all(m >= i for i, m in enumerate(accumulate(x), 1))
        check_native(t, x, right)
    check_reflection([x for x, _ in tail[:PERIOD]])


def test_lower_rate_and_continuation():
    lower_test(1)
    lower_test(2)
    x, _ = deque(connector(), maxlen=1).pop()
    check_loop(
        x,
        1,
        [2, 3, 1, 256, 2],
        [
            block({1, 4, 9, 434}),
            block(range(0, 433, 3)),
            block({2, 426, 430, 433}),
            block(()),
        ],
    )
    check_loop(
        x,
        2,
        [2, 4, 256, 2],
        [block({2, 6, 430, 434}), block(range(0, 433, 4)), block(())],
    )
