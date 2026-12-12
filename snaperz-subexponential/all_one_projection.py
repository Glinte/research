"""First loss of any proper nontrivial mass projection from an all-one row."""

from dataclasses import dataclass, replace
from functools import cache

from snaperz import height, sweep
from two_cut import right_step
from unimodal_kernel_classification import QUIET_435, stream


@dataclass(frozen=True)
class Loss:
    guard: int
    clock: int
    joined: int
    turn_site: int


@cache
def _sample(m, k):
    """Literal bounded representative. Also count visits up to the lost cuts."""
    u = (1,) * m
    y = (1,) * (k+1)
    count = 1  # O_(m+k) at time zero
    for g in range(1, 904):
        u = sweep(u)
        z = right_step(y, u[-1])
        if z is None:
            break
        y = z
        count += y[-1]
    else:
        raise AssertionError("representative failed to lose its two cuts")
    t = g
    r = m - 2
    while True:
        t += 1
        u = sweep(u)
        s = m - height(u)
        if s == r + 1:
            return Loss(g, t, y[0]-1, r), count
        if s != r - 1:
            raise AssertionError("expected a descent or turn")
        r = s


def loss(m, k):
    """For n=m+k, give the first t with pi_m A_n^t O_n != A_m^t O_m."""
    if type(m) is not int or type(k) is not int or m < 2 or k < 1:
        raise ValueError("expected retained mass >=2 and positive tail mass")
    rep = m if m <= 17 else 32 + m % 32
    row, _ = _sample(rep, min(k, 16))
    return replace(row, turn_site=row.turn_site + m-rep)


def direct_extension(m, k):
    """Count only when the projected lap from the end of the drain suffices."""
    row = loss(m, k)
    if row.turn_site or row.joined != k:
        return None
    _, visits = _sample(m, k)
    n = m + k
    period = n-2 + row.clock
    return dict(period=period, epsilon=visits % 2, pulses=(1+visits % 2)*period-n+1)


def certificate():
    """Check all gate identities and representative conditions used in the proof."""
    w = (1,)*16
    for t in range(1, 436):
        w = sweep(w)
        assert not w[-1]
        if t in (1, 5, 15, 435):
            assert w[0] == 2
    assert w == QUIET_435

    # Insert 32 cells between a 96-cell prefix and an arbitrary nonempty tail.
    prefix, block = w*6, w*2
    for _ in range(71):
        out, carry = stream(0, prefix)
        assert out[0] == 0
        prefix = out[1:]
        block, end = stream(carry, block)
        assert end == carry
    assert (len(prefix), len(block)) == (25, 32)

    # All other residues finish within the isolated sixteen-cell phase.
    for r in range(2, 16):
        for k in range(1, 17):
            small = _sample(r, k)[0]
            assert small.clock <= 55
            for h in (1, 2, 3):
                assert _sample(16*h+r, k)[0] == replace(
                    small, turn_site=small.turn_site+16*h)
    # Widths 112/113 and 128/129 start the two pumping families.
    for h in range(2, 9):
        for d in (0, 1):
            m = 16*h+d
            for k in range(1, 17):
                row = _sample(m, k)[0]
                assert row == loss(m, k)
                assert 436 <= row.guard < row.clock <= 506
                assert row.turn_site > 0

    # Truncation of k. For even m, y after a first return uses the head
    # of A^(L-1) O_k. For odd m the first departure tests A^(L-1) O_(k+1).
    for m in (*range(2, 18), *range(32, 64)):
        u = (1,)*(m - m % 2)
        for t in range(1, 437):
            u = sweep(u)
            if u[-1]:
                break
        assert t in (2, 6, 16, 436) and u[-1]
        row = _sample(m, 16)[0]
        assert row.guard == t + (m % 2 == 0)
        assert row.joined == 1 + (m % 2 == 0)
    return True
