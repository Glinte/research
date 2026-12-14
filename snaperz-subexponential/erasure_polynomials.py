"""All-width deletion prefix counts by singleton insertion on finite words."""

from height_queue import singleton
from queue_cycles import drive


def insert(w, paired=False):
    """Insertion of one counting unit, 1 or 20 in physical coordinates."""
    if not paired:
        return singleton(w)
    bits = tuple(b for b in w for _ in range(2))
    return drive((2, 0), bits)[::2]


def levels(ticks, weight=None, paired=False):
    """Yield the nonzero normalized polynomials q(w) by record length.

    Coefficients are in ascending degree. If weight is supplied, keep
    only length + degree <= weight at each level.
    """
    if type(ticks) is not int or ticks < 0:
        raise ValueError("nonnegative horizon required")
    if weight is not None and (type(weight) is not int or weight < ticks):
        raise ValueError("weight must cover the horizon")
    data = {(): (1,)}
    yield data
    for h in range(1, ticks+1):
        degree = h if weight is None else min(h, weight-h)
        result = {}
        for w, q in data.items():
            zero = result.setdefault((0,)+w, [0]*(degree+1))
            for j, c in enumerate(q[:degree+1]):
                zero[j] += c
            if degree and any(q[:degree]):
                # P can merge records. Accumulate all such preimages.
                removed = result.setdefault((0,)+insert(w, paired), [0]*(degree+1))
                for j, c in enumerate(q[:degree]):
                    removed[j+1] -= c
                result[(1,)+w] = [0]+list(q[:degree])
        data = {w: tuple(q) for w, q in result.items() if any(q)}
        yield data


def records(ticks, paired=False):
    """The full table at just the requested horizon."""
    for data in levels(ticks, paired=paired):
        pass
    return data


def terminal_polynomials(ticks, paired=False):
    """Normalized counts of the ordinary terminal bits at outputs 1..ticks."""
    result = {}
    for record, q in records(ticks, paired).items():
        w = record
        observations = []
        while w:
            observations.append(w[0])
            w = insert(w[1:], paired) if w[0] else w[1:]
        values = result.setdefault(tuple(observations), [0]*(ticks+1))
        for i, c in enumerate(q):
            values[i] += c
    return {w: tuple(q) for w, q in result.items()}


def diagonal(limit, allowance=1):
    """K_{m,u}, m=0..limit, retaining just the required denominator terms."""
    if type(limit) is not int or limit < 0 or type(allowance) is not int or allowance < 1:
        raise ValueError("nonnegative limit and positive allowance required")
    if not limit:
        return [1]
    weight = limit+allowance
    result = [1]+[0]*limit
    for h, layer in enumerate(levels(weight-1, weight)):
        j = h-allowance
        if j >= 0:
            silence = layer[(0,)*h]
            for k, c in enumerate(silence[1:], 1):
                result[j+k] -= result[j]*c
    return result
