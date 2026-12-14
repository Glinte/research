"""Check seven mixed terminal masses with n ticks of lookahead."""

from collections import Counter, defaultdict
from itertools import accumulate

from arithmetic_return_family import inverse_sweep
from rank_birth_positive import episodes, recover
from snaperz import states
from test_rank_block_mass import lap


def catalan_cycles(n):
    seen = set()
    for start in states(n):
        if start in seen:
            continue
        rows = [start]
        while (row := inverse_sweep(rows[-1])) != start:
            rows.append(row)
        seen.update(rows)
        yield rows


def terminal(rows, prefix, i, counts, packed):
    """Rotate to an empty row at i, then use both ends of each run."""
    period = len(rows)
    before = [p[i] for p in prefix]
    base = next((t for t, row in enumerate(rows) if not row[i]), None)
    if base is None:
        counts["permanent"] += 1
        assert len(set(before)) == 1
        return [p + 1 for p in before]

    mass = before.copy()
    rise = [0] * period
    for start, end, h, b in episodes(rows[base:] + rows[:base], i):
        counts["runs"] += 1
        value = before[(base + start) % period] + max(b - h, 0)
        rise[(base + start) % period] = max(b - h, 0)
        for t in range(start + 1, end + 1):
            mass[(base + t) % period] = value

    if packed:
        n = len(rows[0])
        reverse = [rise[(-1 - t) % period] for t in range(period + n)]
        record = max(t + n - mass[t % period] for t in range(-n - 1, 0))
        assert recover(n, rise, reverse, mass[0], record, mixed=True) == mass + mass[:1]
    return mass


def check_strips(rows, prefix, mass, count, stats):
    """Replay each entire cyclic strip including its adjusted terminal."""
    n = len(rows[0])
    for r in range(1, n):
        for left in range(r + 1):
            state = rows[0][left:r] + (count[0][r],)
            for t, row in enumerate(rows):
                after = (t + 1) % len(rows)
                assert state == row[left:r] + (count[t][r],)
                step = list(inverse_sweep(state))
                step[0] += prefix[t][left] - prefix[after][left]
                step[-1] += mass[after][r] - mass[t][r]
                state = tuple(step)
            assert state == rows[0][left:r] + (count[0][r],)
            stats["strip ticks"] += len(rows)


def check(n, cycles, *, packed=False, measure=terminal):
    """Pool cyclic starts over every placement of the seven cuts at this width."""
    stats = Counter()
    groups = defaultdict(list)
    next_index, lookahead, target, incoming = [], [], [], []
    for rows in cycles:
        period = len(rows)
        stats["rows"] += period
        prefix = [tuple(accumulate(row, initial=0)) for row in rows]
        fields = [[0] * period] + [
            measure(rows, prefix, i, stats, packed) for i in range(1, n)
        ]
        mass = list(map(bytes, zip(*fields, strict=True)))
        count = [
            bytes(value - p[i] for i, value in enumerate(m))
            for m, p in zip(mass, prefix, strict=True)
        ]
        for row, y in zip(rows, count, strict=True):
            assert all(bool(x) == bool(z) for x, z in zip(row[1:], y[1:], strict=True))
        check_strips(rows, prefix, mass, count, stats)

        for r in range(7, n):
            left = r - 6
            strip = [m[left : r + 1] for m in mass]
            repeated = b"".join(strip) * (2 + n // period)
            offset = len(next_index)
            for t, p in enumerate(prefix):
                # Initial R and n increments are equivalent to n+1 consecutive R rows.
                initial = count[t][left : r + 1], repeated[7 * t : 7 * (t + n + 1)]
                groups[initial].append(offset + t)
                next_index.append(offset + (t + 1) % period)
                lookahead.append(strip[(t + n) % period])
                target.append(p[r])
                incoming.append(p[left])

    # Each step adds one R increment and checks one further output.
    # Equal classes have identical subsequent refinements, covering every K.
    pending = [frozenset(group) for group in groups.values() if len(group) > 1]
    seen = set()
    while pending:
        group = pending.pop()
        if group in seen:
            continue
        seen.add(group)
        assert len({target[u] for u in group}) == 1
        if len({incoming[u] for u in group}) > 1:
            stats["different drivers"] += 1
        split = defaultdict(list)
        for u in group:
            v = next_index[u]
            split[lookahead[v]].append(v)
        pending.extend(frozenset(part) for part in split.values() if len(part) > 1)
    stats["windows"] = len(next_index)
    stats["classes"] = len(seen)
    return stats


def test_all_catalan_starts():
    stats = sum((check(n, catalan_cycles(n)) for n in range(1, 11)), Counter())
    assert stats["rows"] == 23713 and stats["windows"] == 61542
    assert stats["permanent"] and stats["classes"]


def test_packed():
    stats = sum((check(n, [lap(n)], packed=True) for n in range(8, 23)), Counter())
    assert stats["windows"] == 76264
    assert stats["different drivers"]
