"""Finite checks for the all-field span of the ordinary and clamped sweeps.

Matrices use input columns. A deterministic map is stored as a tuple
of destination indices. The dimension computation below is over F_2.
"""

from pulse_lift_basins import clamp
from pulse_lift_extension import sweep


def basin(k):
    root = (0,)*(len(k)+1)
    states = [root]
    index = {root: 0}
    f, h = [], []
    for x in states:
        for rule, trans in ((sweep, f), (clamp, h)):
            y = rule(x, k)
            if y not in index:
                index[y] = len(states)
                states.append(y)
            trans.append(index[y])
    return tuple(states), tuple(f), tuple(h)


def right_product(bits, trans):
    """Right multiply a column-packed binary square matrix by trans."""
    n = len(trans)
    mask = (1 << n)-1
    return sum(((bits >> (n*y)) & mask) << (n*x) for x, y in enumerate(trans))


def binary_dimension(f, h):
    """Enumerate a basis by adjoining right products and reducing over F_2."""
    n = len(f)
    stack = [sum(1 << (i*(n+1)) for i in range(n))]
    basis = {}
    while stack:
        z = stack.pop()
        while z:
            p = z.bit_length()-1
            if p not in basis:
                basis[p] = z
                stack.extend(right_product(z, trans) for trans in (f, h))
                break
            z ^= basis[p]
    return len(basis)


def duration_codes(k):
    """One code per parent, listing child return times along its H path.

    Append a unit threshold to k. The return is to a tie at the new
    final rank. The empty code denotes the parent root.
    """
    parents, _, h = basin(k)
    steps = []
    for u in parents:
        x = u+(u[-1],)
        t = 0
        while True:
            x = sweep(x, k+(1,))
            t += 1
            if x[-1] == x[-2]:
                steps.append(t)
                break
    result = {}
    for j, u in enumerate(parents):
        code = []
        while j:
            code.append(steps[j])
            j = h[j]
        result[u] = tuple(code)
    return result
