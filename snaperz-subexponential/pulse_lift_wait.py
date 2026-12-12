"""Unsampled first occupancy-one clock witnesses in ordinary forward time."""

from dataclasses import dataclass

from arithmetic_return_family import inverse_sweep
from pulse_lift_register import Register
from snaperz import sweep


def commands(bits):
    """Q(k) labels on the physical suffix. The last push is implicit."""
    return tuple(
        k for a in bits for k in ((2, 3, 3) if a else (3, 2, 3))
    )+(3, 3, 2, 3)


def labels(bits, marker):
    """One of three test markers is active, and the final one is a guard."""
    return tuple(
        c for b in bits for c in ((7, 9) if b else (8, 8))
    )+tuple(c-(marker == i) for i, c in enumerate((4, 4, 8)))+(1,)


def driver(word, extra=0):
    """Ordinary row sending Q(k) at each block plus one last P.

    Assumes the suffix always returns a positive value on D.
    """
    t = sum(k+2 for k in word)
    holes = set()
    j = t+1
    for k in word:
        if type(k) is not int or k <= 0:
            raise ValueError('positive block labels required')
        j -= k+2
        holes.add(j)
    return (t+2+extra,)+(0,)*16+(17,)+tuple(
        0 if i in holes else 2-(i-1 in holes) for i in range(1, t+1)
    )


@dataclass(frozen=True)
class Witness:
    left: tuple
    right: tuple
    horizon: int
    hits: tuple

    @property
    def site(self):
        return len(self.left)+2

    def observed(self):
        """Check each positive sweep, including the horizon."""
        x = self.left+self.right
        hits = []
        for t in range(1, self.horizon+1):
            x = sweep(x)
            if x[self.site] == 1:
                hits.append(t)
        return tuple(hits)


def witness(a, b, marker=0, extra=0):
    """Construct independent left and right substrings at n=49r+80+extra."""
    a, b = tuple(a), tuple(b)
    if not a or len(b) != len(a) or any(t not in (0, 1) for t in a+b):
        raise ValueError('use two nonempty bit strings of equal length')
    if marker not in range(3) or type(extra) is not int or extra < 0:
        raise ValueError('use marker 0, 1, 2 and nonnegative padding')
    r = len(a)
    left = driver(commands(a), extra)
    w = labels(b, marker)
    n = 49*r+80+extra
    zeros = n-len(left)-3-len(w)
    x = Register(w, (0,)*zeros).decode()
    right = (0, 0, 0)+inverse_sweep(inverse_sweep(x))
    hits = tuple(
        14*j+10 for j in range(r) if a[j]*b[j]
    )+(14*r+(6, 11, 20)[marker],)
    return Witness(left, right, 14*r+20, hits)


def residual_block(x, k):
    """The commands induced at site i by input Q(k), k>=2."""
    if type(k) is not int or k < 2:
        raise ValueError('Q(k) with k>=2 required')
    v = (0,)+tuple(x)
    trace = []
    for letter in 'P'*(k-2)+'ZZZD':
        a = {'P': v[0]+1, 'Z': v[0], 'D': 0}[letter]
        v = sweep((a,)+v[1:])
        trace.append(v[0])
    return v[1:], tuple(trace)
