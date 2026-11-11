"""Exact witnesses against unordered occupancy summaries.

Constructors use no orbit discovery. Histogram completion paths resample
physical positions and are constraints on a quotient, not actual orbits.
Erodibility of the clock pairs requires an erodible supplied prefix;
the empty prefix and root concatenations used in the audit satisfy this.
"""

from snaperz import sweep


def root(width):
    if type(width) is not int or width < 1:
        raise ValueError('positive integer width required')
    return (width,) + (0,) * (width - 1)


def _catalan_prefix(prefix):
    prefix = tuple(prefix)
    mass = 0
    for i, value in enumerate(prefix, 1):
        if type(value) is not int or value < 0:
            raise ValueError('nonnegative integer occupancies required')
        mass += value
        if mass < i:
            raise ValueError('Catalan prefix inequalities required')
    if mass != len(prefix):
        raise ValueError('balanced Catalan prefix required')
    return prefix


def histogram(state):
    """Positive parts in decreasing order; zeros are implicit at fixed width."""
    return tuple(sorted((a for a in state if a), reverse=True))


def completion(parts):
    """A Catalan histogram completion whose positive-cell count increases.

    Unless all parts are one, its next sweep replaces one largest part a
    by a-1 and a new one. This completion need not be erodible.
    """
    parts = tuple(parts)
    if not parts or any(type(a) is not int or a < 1 for a in parts):
        raise ValueError('nonempty positive integer partition required')
    parts = tuple(sorted(parts, reverse=True))
    return parts + (0,) * (sum(parts) - len(parts))


def completion_path(parts, work=None):
    """Histogram-graph path to all ones, resampling between every edge."""
    state = completion(parts)
    width = len(state)
    current, path = histogram(state), [histogram(state)]
    while len(current) < width:
        state = completion(current)
        following = sweep(state)
        if work is not None:
            work['completion_sweeps'] += 1
            work['completion_gates'] += width - 1
            work['completion_coordinates_written'] += width
        current = histogram(following)
        path.append(current)
    return tuple(path)


def forcing_pair(width):
    """An actual edge with equal positive-cell counts, forcing F to fix q."""
    root(width)  # validate
    if width < 3:
        raise ValueError('width at least three required')
    return ((width - 1, 0, 1) + (0,) * (width - 3),
            (width - 2, 2) + (0,) * (width - 2))


def canonical_alias(width):
    """A R_n and A^-1 R_n; equal histograms, inverse waits n and n-2."""
    root(width)
    if width < 3:
        raise ValueError('width at least three required')
    return ((width - 1, 1) + (0,) * (width - 2),
            (1, width - 1) + (0,) * (width - 2))


def interior_pair(m, prefix=()):
    """Same histogram/common prefix/terminal zero, inverse waits 1 and m-1.

    Empty or joint-root-color prefixes give that color promise when m>=4.
    Root appending preserves erodibility of any erodible prefix.
    """
    if type(m) is not int or m < 4:
        raise ValueError('integer m >= 4 required')
    prefix = _catalan_prefix(prefix)
    return prefix + root(m) + root(2), prefix + root(2) + root(m)


def section_pair(m, prefix=()):
    """Same histogram/common prefix/terminal one, exact clocks 9 and 4."""
    if type(m) is not int or m < 6:
        raise ValueError('integer m >= 6 required')
    prefix = _catalan_prefix(prefix)
    return (prefix + root(m) + root(2) + (1,) * 3,
            prefix + root(2) + root(m) + (1,) * 3)
