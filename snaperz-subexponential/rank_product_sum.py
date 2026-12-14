"""Compare a sum of compressed words with signed arithmetic progressions."""

from carry_return_linear import _field_update, _minor, _template, first_nonzero


def _zero(terms):
    """Test a signed sum of progression indicators by its squared norm."""
    weights = {}
    for c, p in terms:
        weights[p] = weights.get(p, 0)+c
    terms = [(p, c) for p, c in weights.items() if c]
    norm = 0
    for i, (p, x) in enumerate(terms):
        norm += x*x*p.count_terms()
        for q, y in terms[:i]:
            common = p.intersect(q)
            if common is not None:
                norm += 2*x*y*common.count_terms()
    return norm == 0


def _residual(target, start, k, row, basis, origins):
    """Apply the dependent-row identity to the proposed progression sum."""
    rows, columns = basis
    det = _minor(rows, columns, False)
    degree = max(det)

    def shifted(u, poly, sign):
        for exponent, coefficient in poly.items():
            shift = degree-u-exponent
            for value, p in target:
                part = p.shift(shift).clip(0, k-1)
                if part is not None:
                    yield sign*coefficient*value, part

    yield from shifted(start, det, 1)
    for j, u in enumerate(origins):
        trial = rows[:j]+(row,)+rows[j+1:]
        yield from shifted(u, _minor(trial, columns, False), -1)


def equal_sum(w, streams, target):
    """Is the pointwise sum equal to a list of (integer, Progression) terms?"""
    streams = tuple(streams)
    r = len(streams)
    if not r:
        raise ValueError("use at least one stream")
    length = w.size[streams[0]]
    if any(w.size[x] != length for x in streams):
        return False
    target = tuple(target)
    if not target:
        return first_nonzero(w, streams) == length
    bases, origins = {}, {}
    pending = [(0, 1 << length.bit_length())]
    while pending:
        u, k = pending.pop()
        if u >= length:
            continue
        if k == 1:
            expected = sum(x for x, p in target if p.clip(u, u) is not None)
            if expected != sum(w.at(word, u) for word in streams):
                return False
            continue
        if u >= k and u+2*k <= length:
            width = (k-1)//r+1
            templates, row = zip(*(_template(w, x, u, k, width) for x in streams))
            key = k, (u//k) % 2, templates
            if not _field_update(bases, key, row, False):
                if not _zero(_residual(target, u, k, row, bases[key], origins[key])):
                    return False
                continue
            origins.setdefault(key, []).append(u)
        pending.append((u+k//2, k//2))
        pending.append((u, k//2))
    return True
