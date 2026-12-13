"""A common erasure width at two reflected phases of a sweep."""

from dataclasses import dataclass
from math import comb, isqrt

from arithmetic_return_family import inverse_sweep
from snaperz import sweep


@dataclass(frozen=True)
class Alignment:
    width: int
    left: int
    right: int
    wait: int


def arrival_times(prefix, limit):
    """First time at each erasure width encountered before or at limit."""
    times = {len(prefix): 0}
    for t in range(1, limit+1):
        prefix = sweep(prefix)
        if prefix[-1]:
            prefix = prefix[:-1]
            times[len(prefix)] = t
            if not prefix:
                break
    return times


def align(x, y, i, offset):
    """Assume y=D A^offset x and equal balanced cuts i, offset >= i."""
    if not 1 <= i <= min(len(x), len(y), offset):
        raise ValueError("need a positive cut no larger than the offset")
    if sum(x[:i]) != i or sum(y[:i]) != i:
        raise ValueError("need balanced cuts")
    left = arrival_times(x[:i], offset-i)
    right = arrival_times(y[:i], offset-i)
    for k in range(i, -1, -1):
        if k not in left or k not in right:
            break
        d = offset-k-left[k]-right[k]
        if d < 0:
            break
        answer = Alignment(k, left[k], right[k], d)
    return answer


def max_width(i):
    """Largest k allowed by the separate bound on the number of pushes."""
    if i < 1:
        raise ValueError("need positive site index")
    r = (isqrt(16*i-7)-1)//2
    r += r*r+r+2 < 4*i
    return i-r


def idle_limits(limit):
    """Maximum idle counts while the original site remains empty.

    Start on a pile large enough to keep sending on every idle tick.
    Record both the unrestricted maximum at each number of drops and
    the maximum allowing one more drop with the site still empty.
    """
    any_end = [0]*(limit+1)
    can_drop = [0]*(limit+1)

    def visit(w, idle):
        j = len(w)
        any_end[j] = max(any_end[j], idle)
        z = (0,)+sweep(w)
        if z[-1]:
            return
        can_drop[j] = max(can_drop[j], idle)
        if j == limit:
            return
        while not z[-1]:
            visit(z, idle)
            z = sweep((z[0]+1,)+z[1:])
            idle += 1

    visit((), 0)
    return any_end, can_drop


def schedules(drops, idle, after):
    """All drop/idle words ending on a drop and still empty after more pushes."""
    def push(w):
        return sweep((w[0]+1,)+w[1:])

    def visit(w, left, code):
        j = len(w)+1
        z = (0,)+sweep(w)
        if z[-1]:
            return
        code += "1"
        if j == drops:
            if left:
                return
            for _ in range(after):
                z = push(z)
                if z[-1]:
                    return
            yield code
            return
        # At most h-1 pushes at each h from j to drops-1.
        if left > (drops-j)*(drops+j-3)//2:
            return
        while not z[-1] and left >= 0:
            if j+1 < drops or not left:
                yield from visit(z, left, code)
            if not left:
                break
            z = push(z)
            left -= 1
            code += "0"

    yield from visit((), idle, "")


def undo(prefix, code):
    """Reconstruct an eraser input or reject an impossible idle tick."""
    for bit in reversed(code):
        if bit == "1":
            prefix += (1,)
        elif prefix[-1]:
            return None
        prefix = inverse_sweep(prefix)
    return prefix


def extension():
    """Two remaining cases for the uniform site-28 result."""
    words = list(schedules(12, 32, 4))
    prefix = (1,)*16
    valid = 0
    for _ in range(45):
        valid += sum(undo(prefix, code) is not None for code in words)
        prefix = sweep(prefix)
    return len(list(schedules(10, 25, 1))), len(words), valid


def full_period(n, i):
    """Sufficient condition for period p at zero-based site i."""
    if not 0 <= i < n:
        raise ValueError("invalid site")
    if n <= 52 or i <= 28:
        return True
    if n < 3*i:
        return False
    k = max_width(i)
    if k < 16:
        return True
    if k >= n.bit_length()+2:
        # C_j >= 2 C_(j−1) for j>=2.
        return False
    # C_k−C_(k−1) counts terminal-zero rows.
    return n > 3*k+1+comb(2*k, k)//(k+1)-comb(2*k-2, k-1)//k
