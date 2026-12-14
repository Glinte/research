"""Audit the collision tails, including every starting placement on small cycles."""

from rank_birth_tail import replay_clock, tail
from test_rank_birth_mixed import catalan_cycles, check
from test_rank_block_mass import lap


def read(rows, prefix, i, stats, packed):
    bits, mass = tail(rows, i)
    n = len(rows[0])
    period = len(rows)
    q = [m - w for m, w in zip(mass, bits, strict=True)]
    assert all(0 <= m <= n for m in q)
    for t, bit in enumerate(bits):
        u = (t + 1) % period
        if bit:
            assert rows[t][i] and rows[t][i - 1]
            assert q[t] == prefix[t][i] and q[u] == q[t] + 1
        if q[u] < q[t]:
            assert rows[u][i] and not rows[t][i]
        assert max(0, q[u] - q[t]) == bit
        if bit and not bits[u]:
            assert not rows[u][i]
            assert not bits[(t + 2) % period]
    if packed:
        reverse = [bits[(-1 - t) % period] for t in range(period + n)]
        assert replay_clock(n, q[0], bits, reverse) == q + q[:1]
        for start in range(min(n, period)):
            stamps = range(start, start + 3 * n)
            observed = [bits[t % period] for t in stamps]
            backward = [bits[(-1 - t) % period] for t in range(start, start + 4 * n)]
            assert replay_clock(n, q[start], observed, backward) == [
                q[t % period] for t in range(start, start + 3 * n + 1)
            ]
    return mass


def test_all_cycles():
    total = sum(
        check(n, catalan_cycles(n), measure=read)["windows"] for n in range(1, 11)
    )
    assert total == 61542


def test_root_cycles():
    stats = [check(n, [lap(n)], packed=True, measure=read) for n in range(8, 23)]
    assert sum(s["windows"] for s in stats) == 76264
    assert sum(s["different drivers"] for s in stats) > 0


def test_larger_clocks():
    for n in range(23, 29):
        rows = lap(n)
        for i in range(1, n):
            bits, mass = tail(rows, i)
            rev = [bits[(-1 - t) % len(bits)] for t in range(len(bits) + n)]
            result = replay_clock(n, n, bits, rev)
            assert result[-1] == n
            assert all(
                m == v + w for m, v, w in zip(mass, result[:-1], bits, strict=True)
            )
