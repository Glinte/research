"""Reversible filter collisions at K-fixed canonical midpoint candidates.

Every returned candidate is in the even erodible root sector, sharing
an explicit canonical anchor's filter output and its section clock.
Across all data at fixed width at most one candidate is canonical.
See orbit-lift-filters.md.
"""

from math import lcm

from arithmetic_return_family import inverse_sweep
from orbit_lift_packets import packet


def block_multiple(q):
    """Common multiple of 24 and both letter orders of any q-state filter."""
    if type(q) is not int or q < 1:
        raise ValueError("positive number of states required")
    result = 24
    for i in range(2, q+1):
        result = lcm(result, i)
    return result


def universal_bound(n, q):
    """Symbolic family exponent and size of common physical margins."""
    if type(n) is not int or n < 2 or n % 2:
        raise ValueError("positive even width required")
    unit = block_multiple(q)
    threshold = 3*unit*8**q
    if n < threshold:
        return None
    b = n//threshold*unit
    return dict(base=b, width=b*8**q, levels=q, exponent=b//4-2,
                common_prefix=b*8**q//2, trailing_zeros=b-1)


def inverse_ramp(n, h):
    """I^h R_n using only the growing prefix of length h."""
    if type(n) is not int or type(h) is not int or not 0 <= h < n:
        raise ValueError("ramp time out of range")
    u = ()
    for _ in range(h):
        u = inverse_sweep(u+(1,))
    return u+(n-h,)+(0,)*(n-h-1)


def select_loop(start, actions):
    """A nonempty subsequence, in input order, returning to start.

    With fewer actions than states this may return None.
    """
    paths = {start: ()}
    for i, action in enumerate(actions):
        old = tuple(paths.items())
        for s, path in old:
            t = action[s]
            if t == start:
                return path+(i,)
            if t not in paths:
                paths[t] = path+(i,)
    return None


def collision(automaton, n, bits, base=None):
    """Construct one of a family of distinct collisions in polynomial time.

    By default the symbolic width bound guarantees a collision.
    With a custom base an earlier repetition can suffice. In this case
    None means only that the available levels did not give one.
    """
    if not automaton.reversible:
        raise ValueError("both binary transitions must be permutations")
    bound = universal_bound(n, automaton.size)
    if base is None:
        if bound is None:
            raise ValueError("width below the universal threshold")
        base = bound["base"]
    if type(base) is not int or base < 1 or base % block_multiple(automaton.size):
        raise ValueError("base must be a positive multiple of the block modulus")
    bits = tuple(bits)
    if len(bits) != base//4-2 or any(bit not in (0, 1) for bit in bits):
        raise ValueError("expected base/4-2 binary data entries")
    levels, width = [], base
    while 24*width <= n and len(levels) < automaton.size:
        levels.append(width)
        width *= 8
    if not levels:
        return None
    anchor = inverse_ramp(n, width//2)
    start = automaton.read(anchor)
    packets = {}

    def actions():
        for b in reversed(levels):
            packets[b] = packet(b, bits+(0,)*(b//4-2-len(bits)))
            u = inverse_ramp(2*b+1, 2*b)[:-1]
            yield tuple(automaton.read(packets[b], automaton.read(u, s))
                        for s in range(automaton.size))

    indices = select_loop(start, actions())
    if indices is None:
        return None
    chosen = tuple(levels[-i-1] for i in indices)
    blocks = []
    top = width
    for b in chosen:
        blocks.extend((inverse_ramp(top-4*b, 2*b), packets[b]))
        top = b
    z = tuple(v for block in blocks for v in block)+(top,)+(0,)*(top-1)
    y = inverse_ramp(n-width, width//2)+z
    if automaton.read(y) != start:
        raise AssertionError("packet cancellation failed")
    return dict(candidate=y, anchor=anchor, output=start, delay=width//2,
                chosen=chosen)
