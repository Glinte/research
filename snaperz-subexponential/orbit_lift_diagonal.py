"""One diagonal for the ordinary and paired eroders.

The C triangle sends the staggered sector to positions duplicated in
adjacent pairs. In these coordinates one erasure either removes a final
maximal rank or takes a Fuss sweep. See orbit-lift-diagonal.md.
"""

from arithmetic_return_family import inverse_sweep
from controlled_peak import occupancies, positions
from cut_reflection import triangle
from fuss_sweep import sweep as fuss
from snaperz import sweep


def encode(x, k):
    """Ordinary or staggered occupancy to a k-Dyck position word."""
    if k not in (1, 2):
        raise ValueError("use k=1 for all states or k=2 for the staggered sector")
    x = tuple(x)
    if not x:
        return ()
    positions(x)
    p = positions(triangle(sweep(x) if k == 1 else x))
    if k == 2 and p[::2] != p[1::2]:
        raise ValueError("staggered even sector required")
    return p[::k]


def decode(w, k):
    """Inverse of encode, including the empty eroder."""
    if k not in (1, 2):
        raise ValueError("use k=1 or 2")
    w = tuple(w)
    if not w:
        return ()
    y = occupancies(a for b in w for a in (b,)*k)
    x = triangle(y, inverse=True)
    if k == 2:
        return x
    # Inverse of the extra ordinary sweep in the k=1 encoding.
    return inverse_sweep(x)


def remove_or_sweep(w, k):
    """G at k=1, G^2 at k=2, with a removal indicator."""
    if not w:
        return (), False
    if w[-1] == k*(len(w)-1):
        return w[:-1], True
    return fuss(w, k), False


def contacts(w, k, limit):
    """Greedy removal times from one full-width orbit. None on cutoff.

    'elapsed' counts full-width Fuss sweeps. 'code' gives actual
    ordinary deletion times, including the removal steps.
    """
    if k not in (1, 2) or type(limit) is not int or limit < 0:
        raise ValueError("expected k=1,2 and a nonnegative sweep limit")
    w = tuple(w)
    if w:
        occupancies(a for b in w for a in (b,)*k)
    left, code = len(w), []
    for elapsed in range(limit+1):
        while left and w[left-1] == k*(left-1):
            left -= 1
            for _ in range(k):
                code.append(k*elapsed+len(code)+1)
        if not left:
            return dict(elapsed=elapsed, code=tuple(code))
        if elapsed < limit:
            w = fuss(w, k)
    return None


def root_erasure_table(m, limit):
    """H(R_2),...,H(R_(2m)) from one orbit, using None on cutoff."""
    if type(m) is not int or m < 1 or type(limit) is not int or limit < 0:
        raise ValueError("positive half-width and nonnegative sweep limit required")
    times = [None]*m
    w = tuple(range(m))
    markers = tuple(range(1, m+1))
    for t in range(limit+1):
        keep = [0]
        for j, site in enumerate(w):
            keep.append(keep[-1] if site == 2*j else j+1)
        markers = tuple(keep[j] for j in markers)
        for j, left in enumerate(markers, 1):
            if not left and times[j-1] is None:
                times[j-1] = 2*(j+t)
        if not markers[-1] or t == limit:
            break
        w = fuss(w, 2)
    return tuple(times)
