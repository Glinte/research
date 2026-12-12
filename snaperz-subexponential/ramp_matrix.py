"""Crossed initial and final ramps of the binary Fredkin sweep."""

from arithmetic_return_family import inverse_sweep
from facilitated_sweep import dyck


def ramps(n, shift=0):
    """Factor three arrays of ramps at position n+shift (prefix length).

    Return the common index set and dictionaries of prefixes and suffixes
    for the initial word, its next word, and the final word, in that order.
    A choice i,j from the index set uses mass n-i+j.
    """
    if type(n) is not int or n < 3 or type(shift) is not int:
        raise ValueError('integer width at least three and integer shift required')
    left = n+shift
    first = max(1, shift+1, (1-shift)//2)
    last = min((n-1)//2, left//2)
    if first > last:
        raise ValueError('no witnesses at this cut')
    rows, cols = {}, {}
    u = ()
    for i in range(1, last+1):
        previous, u = u, inverse_sweep(u+(1,))
        if i < first:
            continue
        lead = '1' * (n-2*i)
        rows[i] = (dyck(u)+'1'*(left-2*i), (dyck(previous) if previous else '')+'1'*(left-2*i+2),
                   lead+('01'*n)[:2*i+shift])
        tail = '0' * (n-i-1)
        cols[i] = ('1'*(i-shift)+tail, '1'*(i-shift-1)+tail+'0',
                   ('01'*n)[-(2*i-shift):]+'0'*(n-1-2*i))
    return range(first, last+1), rows, cols


def diagonal(n, h, g, modulus=None, shift=0):
    """Evaluate the obstruction matrix for a potential h and invariant g.

    Use g=0 for the terminal cost. A partial additive clock uses h=0
    outside its domain and g equal to its support for the elapsed cost.
    """
    indices, rows, cols = ramps(n, shift)
    out = []
    for i in indices:
        p, _, q = rows[i]
        row = []
        for j in indices:
            s, _, t = cols[j]
            v = h(p+s) - h(q+t) + (2*i+j)*g(p+s)
            row.append(v if modulus is None else v % modulus)
        out.append(tuple(row))
    return tuple(out)
