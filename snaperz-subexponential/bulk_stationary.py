"""Infinite-line Snaperz queries and exact stationary-law certificates.

The caller supplies coordinates through read(index). The forward query needs
a preceding 00; its optional cap raises without returning an approximate value.
See bulk-stationary-law.md. No canonical period evaluator is provided.
"""

from collections import Counter
from fractions import Fraction


def gate(a, b):
    if a == 0:
        return a, b
    if a == 1:
        return b + 1, 0
    return a - 1, b + 1


def flux(a, b):
    return a * (b == 0) - (a > 0)


def inverse_window(read, left, right, work=None):
    """Inclusive radius-one window, with the actual two outside coordinates."""
    if left > right:
        raise ValueError('nonempty interval required')
    if work is None:
        work = Counter()
    x = tuple(read(i) for i in range(left - 1, right + 2))
    work['coordinate_reads'] += len(x)
    f = tuple(flux(a, b) for a, b in zip(x, x[1:]))
    work['flux_edges'] += len(f)
    return tuple(x[i] + f[i - 1] - f[i] for i in range(1, len(x) - 1))


def forward_window(read, left, right, work=None, scan_cap=None):
    """Exact almost-sure inverse of the bulk rule under geometric products.

    A 00 pair sets the carried occupancy to zero after its second cell,
    regardless of everything to the left. Read leftward until that certificate.
    scan_cap counts examined pairs, not the later deterministic forward work.
    """
    if left > right or (scan_cap is not None and scan_cap < 1):
        raise ValueError('nonempty interval and positive optional scan cap required')
    if work is None:
        work = Counter()
    cache = {}

    def value(i):
        if i not in cache:
            cache[i] = read(i)
            work['coordinate_reads'] += 1
        return cache[i]

    j = left
    attempts = 0
    while True:
        if scan_cap is not None and attempts == scan_cap:
            raise RuntimeError('no reset pair found within scan cap')
        attempts += 1
        work['reset_pairs_examined'] += 1
        if value(j - 1) == 0 and value(j) == 0:
            break
        j -= 1
    carrier = 0
    answer = []
    for i in range(j, right + 1):
        output, carrier = gate(carrier, value(i + 1))
        work['forward_gates'] += 1
        if i >= left:
            answer.append(output)
    return tuple(answer)


def geometric(q):
    q = Fraction(q)
    if not 0 <= q < 1:
        raise ValueError('0 <= q < 1 required')
    return q


def stationary_statistics(q):
    q = geometric(q)
    return dict(mean_occupancy=q / (1 - q), mean_flux=Fraction(0),
                flux_variance=2 * q * q / (1 - q),
                negative_flux_probability=q * q,
                positive_flux_probability=(1 - q) * q * q)


def iid_image_marginal(probabilities):
    """Exact one-cell pushforward of a finitely supported rational iid law."""
    probabilities = tuple(map(Fraction, probabilities))
    if any(p < 0 for p in probabilities) or sum(probabilities) != 1:
        raise ValueError('probability vector required')
    result = Counter()
    for a, pa in enumerate(probabilities):
        for b, pb in enumerate(probabilities):
            for c, pc in enumerate(probabilities):
                if pa * pb * pc:
                    result[b + flux(a, b) - flux(b, c)] += pa * pb * pc
    return dict(sorted(result.items()))
