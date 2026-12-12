"""Erodible even-sector signal transport between consecutive terminal visits."""

from collections import Counter
from itertools import accumulate, product

from arithmetic_return_family import inverse_sweep
from critical_window import inverse_wait
from queue_cycles import step
from ring_dynamics import ring_inverse
from snaperz import sweep


PAIRS = (
    ("80000000", "60000110"),
    ("41111000", "21113000"),
    ("202020", "400020"),
    ("600000", "400110"),
    ("61100000", "41100110"),
    ("21111110", "20202110"),
    ("4000", "2110"),
)
WORDS = tuple(tuple(tuple(map(int, row)) for row in pair) for pair in PAIRS)
DRIVE = (0,)*10+(1,)*4


def encode(bits):
    bits = tuple(bits)
    if not bits or len(bits) % 7 or any(b not in (0, 1) for b in bits):
        raise ValueError("use a nonempty multiple of seven bits")
    return tuple(a for j, b in enumerate(bits) for a in WORDS[j % 7][b])


def root(n):
    return (n,)+(0,)*(n-1)


def certificate():
    """Verify local hypotheses for erasure, staggering and signal speed."""
    blocks = [encode(b) for b in product((0, 1), repeat=7)]
    assert len(set(blocks)) == 128
    suffixes = set()
    for x in blocks:
        assert len(x) == sum(x) == 48
        assert x[0] % 2 == 0 and x[-1] == 0
        for a, b in zip(x[1::2], x[2::2]):
            assert (a == 0 and b % 2 == 0) or (a % 2 == b % 2 == 1)
        for i, d in enumerate(accumulate(a-1 for a in x), 1):
            assert d >= 0
            if d == 0:
                suffixes.add(x[max(0, i-16):i])
        y = x
        for bit in DRIVE:
            out, y = step(y, bit)
            assert bit == out
        assert x == y
    endings = {x[-16:] for x in blocks} | {(0,)*16}
    checks = {(y+x)[-16:] for x in suffixes for y in endings}
    waits = Counter(map(inverse_wait, checks))
    assert None not in waits

    zero = blocks[0]
    rows = [zero+x+zero for x in blocks]
    windows = []
    for t in range(15):
        varying = [i-48 for i, values in enumerate(zip(*rows))
                   if len(set(values)) > 1]
        windows.append((min(varying), max(varying)-47))
        if t < 14:
            rows = [ring_inverse(x) for x in rows]
    return waits, windows


def special_timer(length):
    return (5, 1, 0, 0, 0, 0)+(1,)*length


def timer(k):
    if type(k) is not int or k < 68 or k % 2:
        raise ValueError("even gap >=68 required")
    if k % 4:
        return (1,)*(k//2+1)
    return special_timer(k//2-10)


def timer_certificate():
    """Check all ordinary and affine cases in the 2L+20 timer proof."""
    length = 24
    x = special_timer(length)
    for _ in range(10):
        x = inverse_sweep(x)
    assert x == (1, 1, 1, 1, 5, 1, 7)+(1,)*(length-11)+(0,)*10
    # Propagate the coefficient of L-24 separately. Any comparison
    # made on this cell has a strictly positive constant term.
    y = [14, 1, 1, 1, 5, 1, 7]+[0]*23
    mark = 0
    for _ in range(22):
        for i in range(len(y)-2, -1, -1):
            a, b = y[i:i+2]
            assert y[mark] > 0
            if not a:
                continue
            if b:
                y[i], y[i+1] = a+1, b-1
            else:
                y[i], y[i+1] = 1, a-1
                if mark == i:
                    mark += 1
        assert not y[-1]
    assert mark == 6 and tuple(y) == (2, 0, 4, 0, 0, 0)+root(24)


def geometry(k):
    if type(k) is not int or k < 169:
        raise ValueError("clock >=169 required")
    t = k-1
    return (t+48)//48, t//168, (t+4*(t//14)+52)//48


def minimum_width(k, head=18, returning=True):
    if returning and k % 2:
        raise ValueError("terminal return requires even k")
    return head+48*sum(geometry(k))+(k+2 if returning else 0)


def witness(k, bits, n=None, head=18, returning=True):
    """Return (x,y,cut) with A^k y = x, optionally the next terminal visit."""
    left, size, right = geometry(k)
    if type(head) is not int or head < 18 or head % 2:
        raise ValueError("even head >=18 required")
    least = minimum_width(k, head, returning)
    if n is None:
        n = least
    if type(n) is not int or n % 2 or n < least:
        raise ValueError("insufficient or odd width")
    bits = tuple(bits)
    if len(bits) != 7*size:
        raise ValueError("expected seven bits per data group")
    message = encode((0,)*(7*left)+bits+(0,)*(7*right))
    end = timer(k) if returning else ()
    guard = n-head-len(message)-len(end)
    if not returning:
        head += guard
        guard = 0
    x = sweep(root(head)+message+(root(guard) if guard else ()))+end
    cut = head+48*(left+size)
    y = x
    for _ in range(k):
        y = inverse_sweep(y)
    return x, y, cut
