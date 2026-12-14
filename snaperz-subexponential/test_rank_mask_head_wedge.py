"""Section wedges, pile tags and mass bounds, including cyclic windows."""

from rank_mask_head_cycle import section_row
from snaperz import states
from test_rank_block_mass import lap
from test_rank_charge_seventeen import inverse

MARGINS = {1: 1, 2: 3, 3: 3, 4: 9, 8: 23, 16: 451}


def check_cycle(rows, paired=False):
    n = len(rows[0])
    period = len(rows)
    for width, margin in MARGINS.items():
        if width >= n:
            continue
        visits = [t for t, x in enumerate(rows) if not any(x[1 : width + 1])]
        total_reserved = total_weight = 0
        for j, t in enumerate(visits):
            head = rows[t][0]
            start = t - head + 1
            prev = visits[j - 1] - (period if not j else 0)
            assert start == prev + margin
            ramp = rows[start % period]
            assert ramp[0] == 1 and all(ramp[:head]) and (head == n or not ramp[head])
            if paired:
                assert head % 2 == 0 and all(x % 2 for x in ramp[:head])
            for s in range(head):
                row = rows[(start + s) % period]
                assert row[0] == s + 1
                assert row[1 : head - s] == ramp[1 : head - s]
                if head - s < n:
                    assert not row[head - s]
            total_weight += head + sum(
                max(0, head - margin * (2**r - 1) - 1)
                for r in range(1, n.bit_length() + 1)
            )
            sum_heads = reserved = head
            tags = set()
            for age in range(1, n.bit_length() + 1):
                laps, v = divmod(j - age, len(visits))
                origin = visits[v] + period * laps
                old = rows[origin % period][0]
                limit = margin * (2**age - 1)
                sum_heads += old
                reserved += max(0, old - limit - 1)
                if old > limit:
                    i = 0
                    for tick in range(origin, start):
                        x = rows[tick % period]
                        if i + 1 == n or not x[i + 1]:
                            assert x[i] > 1
                            i += 1
                    assert i not in tags and i <= limit and ramp[i] >= old - i
                    tags.add(i)
                assert reserved <= head + sum(ramp[i] - (i < head) for i in tags)
                k = age + 1
                assert sum_heads <= n + margin * (2**k - k - 1) + k - 1
            total_reserved += reserved
        assert total_reserved == total_weight <= n * len(visits)


def test_packed():
    for n in range(2, 31):
        check_cycle(lap(n), paired=n % 2 == 0)


def test_other_cycles():
    for n in range(2, 10):
        seen = set()
        for x in states(n):
            if x in seen:
                continue
            rows = []
            while x not in seen:
                seen.add(x)
                rows.append(x)
                x = inverse(x)
            assert x == rows[0]
            check_cycle(rows)


def test_large_heads():
    # Keep the first two tags in a sixteen-zero example long enough that
    # their contributions are both nonzero. Use a radius-one buffer.
    p = 1830
    head = p - 450
    margin = MARGINS[16]
    ticks = p + margin
    start = section_row(p)
    x = start[: head + ticks]
    tags = []
    for t in range(ticks):
        if t in (0, p):
            assert x[:head] == start[:head]
            tags.append(0)
        tags = [i + (x[i + 1] == 0) for i in tags]
        x = inverse(x)[:-1]
    assert len(x) == head and all(x)
    assert tags[1] < tags[0]
    for age, i in enumerate(reversed(tags), 1):
        limit = margin * (2**age - 1)
        assert i <= limit and x[i] >= head - i
        assert head - limit - 1 > 0
