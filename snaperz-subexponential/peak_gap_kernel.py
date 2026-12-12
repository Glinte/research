"""Portal and period at the two walls after a unimodal kernel's own wall."""

from dataclasses import dataclass

# For each certified width K, the exponent is the first terminal-one time
# from O_K less one. See unimodal-return-kernels.md.
EXPONENTS = {1: 0, 2: 1, 3: 0, 4: 5, 8: 15, 16: 435}


def diagonal(word):
    """Three cells of mass M to a diagonal of the (M+2)-gon."""
    a, c, w = word
    if min(word) < 0 or a < 1 or a + c < 2 or sum(word) < 3:
        raise ValueError("three cells must satisfy the prefix inequalities")
    return a - 1, a + c if c else a + w + 1


def decode(h, edge):
    """Inverse of diagonal at polygon size h=M+2."""
    i, j = edge
    if not (h >= 5 and 0 <= i < j - 1 < h - 1 and (i, j) != (0, h - 1)):
        raise ValueError("expected a polygon diagonal")
    a = i + 1
    c = 0 if j == h - 1 else j - a
    return a, c, h - 2 - a - c


def reflect(h, q, edge):
    """Apply A^q D to a diagonal."""
    return tuple(sorted((h - 1 - q - v) % h for v in edge))


def tail_reflect(h, d, edge):
    """Apply D_tail A_tail^d to a diagonal."""
    i, j = edge
    if j == h - 1:
        return edge
    return i, i + 2 + (i + 1 + d - j) % (h - 3 - i)


def ternary_portal(h, d, q):
    """Root and X on the same induced cycle, for arbitrary d and q."""
    if h < 5:
        raise ValueError("the polygon needs at least five vertices")
    return q % h == 1 or (q % h == 0 and d % (h - 3) == 0)


@dataclass(frozen=True)
class KernelLap:
    period: int
    present: bool
    returns: int


def kernel_lap(kernel, residual, b):
    """Width K+s and mass K+s+b-1, s in {2,3}, K a certified kernel.

    Returns the primitive sweep period, membership of the given portal
    and the number of returns to the kernel section. There are at most
    six returns, with at most four outside two exceptional masses.
    """
    if kernel not in EXPONENTS or residual not in (2, 3) or b < 1:
        raise ValueError("expected a known kernel, residual 2 or 3 and b >= 1")
    d, q = 2*kernel - 1, EXPONENTS[kernel]
    m = residual + b - 1
    if residual == 2:
        a = 1 + (-q) % m
        period = m + d + q
        if a != m:
            period += a + d + q
        return KernelLap(period, q % m == 0, 1 + (a != m))
    h = m + 2
    edge = root = h - 3, h - 1
    period = 0
    for steps in range(1, 7):
        period += edge[0] + 1 + d + q
        edge = tail_reflect(h, d, reflect(h, q, edge))
        if edge == root:
            return KernelLap(period, ternary_portal(h, d, q), steps)
    raise AssertionError("kernel lap exceeded the ternary bound")
