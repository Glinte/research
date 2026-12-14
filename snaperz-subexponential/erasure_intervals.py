"""Growing the covered suffix of an inverse trajectory at either end of time.

Rows are finite Catalan tuples, including (). A length-h interval starts at
the supplied row and includes inverse times 0 through h-1. For either kind
of extension the added prefix is read at the OLD starting time.
"""

from cut_reflection import inverse_sweep
from snaperz import sweep


def split(x, h):
    """Split immediately after the rightmost site missed during h inputs."""
    if type(h) is not int or h < 0:
        raise ValueError("nonnegative horizon required")
    y = x
    missing = (1 << len(x))-1
    for _ in range(h):
        if not missing:
            break
        for i, count in enumerate(y):
            if count:
                missing &= ~(1 << i)
        y = inverse_sweep(y)
    cut = missing.bit_length()
    return x[:cut], x[cut:]


def layer(x, h, earlier=False):
    """Can x be added to a window of length h in this direction?"""
    return (not split(x, h)[1]
            and not split(sweep(x) if earlier else x, h+1)[0])


def extend(y, x, earlier=False):
    """Add the specified layer to y. Return the new starting row."""
    return sweep(x+y) if earlier else x+y


def contract(z, h, earlier=False):
    """Return (layer, inner row) when trimming length h+1 to h."""
    return split(inverse_sweep(z) if earlier else z, h)


def swap(h, later, earlier):
    """Change later-then-earlier extensions to earlier-then-later."""
    new_later, first = split(sweep(earlier+later), h+1)
    return inverse_sweep(first), new_later


def unswap(h, earlier, later):
    """Return (output layer h, next carrier) in the inverse sweep."""
    next_carrier, output = split(inverse_sweep(later)+earlier, h+1)
    return output, next_carrier


def inverse_layers(layers):
    """Apply I to a finite sequence of valid later layers, low to high."""
    carrier = inverse_sweep(layers[0]) if layers else ()
    out = []
    while carrier or len(out)+1 < len(layers):
        h = len(out)
        above = layers[h+1] if h+1 < len(layers) else ()
        y, carrier = unswap(h, carrier, above)
        out.append(y)
    return out


def shorten(x, h):
    """Expose the final one, erase it, rewind and retain h-coverage."""
    if not x or split(x, h)[0]:
        raise ValueError("need a nonempty covered row")
    t = 0
    while not x[-1]:
        x = inverse_sweep(x)
        t += 1
    x = x[:-1]
    for _ in range(t):
        x = sweep(x)
    return t, x
