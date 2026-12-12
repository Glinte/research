"""The median projection of a reflected root extension reads erasure clocks.

See orbit-lift-metric.md. The extension width is a positive integer,
possibly much larger than the explicit input. No oracle is assumed in
the literal constructor. The inverse reduction uses scalar queries.
"""

from arithmetic_return_family import inverse_sweep
from crossing_duality import catalan
from reflection_bridge import contact_reflection_diagonal as reflection
from snaperz import sweep


def _scan(x, k):
    """Stop at the k-th nondeletion, skipping any proved final cycle."""
    t, idle = 0, 0
    deletions, seen = [], {}
    while idle < k:
        if x in seen:
            period = t-seen[x]
            skip = (k-idle)//period*period
            idle += skip
            t += skip
            if idle == k:
                break
            seen.clear()
        seen[x] = t
        t += 1
        x = sweep(x) if x else ()
        if x and x[-1]:
            deletions.append(t)
            x = x[:-1]
            seen.clear()
        else:
            idle += 1
    return tuple(deletions), x


def _area(n, occupancies):
    return n*(n-1)//2-sum(i*a for i, a in enumerate(occupancies))


def profile(x, k):
    """Compute K(x||R_k), its interval projection, and distances.

    Both returned words omit a suffix of k-1 zeros. Work is still
    linear in the executed erasure trajectory before any cycle skip.
    """
    if type(k) is not int or k < 1:
        raise ValueError("positive extension width required")
    x = catalan(tuple(x)) if x else ()
    n = len(x)+k
    deletions, residual = _scan(x, k)
    t = len(deletions)+k
    times = (0,)+deletions+(t,)
    runs = tuple(b-a for a, b in zip(times, times[1:]))[::-1]
    core = reflection(residual)
    projected = (1,)*len(core)+runs
    length = _area(n, projected)
    defect = _area(len(core), core)
    return dict(reflection=core+runs, projection=projected, zeros=k-1,
                interval_distance=defect, projected_length=length,
                distance_ones=length+defect, distance_root=n*(n-1)//2-length+defect,
                residual=residual, idle_time=t, deletions=deletions)


def decode(m, projected_length):
    """Recover every finite deletion time from scalar extension queries.

    The oracle takes a positive integer k and returns the distance from
    O_(m+k) to the interval projection of K(x||R_k), for fixed unknown x.
    """
    if type(m) is not int or m < 0:
        raise ValueError("nonnegative prefix width required")
    cache = {1: 0}

    def length(k):
        if k not in cache:
            cache[k] = projected_length(k)
        return cache[k]

    def count(k):
        return length(k+1)-length(k)-k

    upper = 4**m
    finite = count(upper)
    if not 0 <= finite <= m:
        raise ValueError("inconsistent oracle")
    times = []
    for i in range(1, finite+1):
        lo, hi = 1, upper
        while lo < hi:
            mid = (lo+hi)//2
            if count(mid) < i:
                lo = mid+1
            else:
                hi = mid
        times.append(i+lo-1)
    return dict(deletions=tuple(times), core=m-finite, queries=len(cache)-1)


def extend_reflection(z, p):
    """Update K after appending a particle at p on the right.

    The old occupancy word supplied here is z=K(x). The extension adds
    one unit and one trailing site, with 0<=p<=len(x).
    """
    z = catalan(tuple(z)) if z else ()
    n = len(z)
    if type(p) is not int or not 0 <= p <= n or any(z[p+1:]):
        raise ValueError("the new rank must be at or after the last old rank")
    front = inverse_sweep((z+(0,))[:p+1])
    return front[:-1]+(front[-1]+1,)+(0,)*(n-p)
