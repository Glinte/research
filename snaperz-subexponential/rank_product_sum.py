"""Compare a sum of compressed words with progression or product targets."""

from carry_return_linear import _field_update, _minor, _template, first_nonzero
from level_history import Check
from local_history_words import Progression
from rank_relation import Relation, _expand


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


def _negate(x):
    return -x


class ProductSum(Relation):
    """Verify A*B=sum(streams), charging only difficult factors of (A,B)."""

    def __init__(self, words, scale):
        super().__init__(words, scale, None)
        self.maps = Check(words)

    def _decompose(self, node):
        n = self.w.size[node]
        for q in range(1, self.scale+1):
            classes = {}
            for (r, value), hits in self.positions(node, q).items():
                classes.setdefault(r, []).append((value, hits))
            terms = []
            for r, group in classes.items():
                full = Progression(r, r+q*((n-1-r)//q), q)
                expansion = _expand(group, full)
                if expansion is None:
                    break
                terms.extend((c*sign, p) for c, sign, p in expansion if c)
            else:
                return terms
        return None

    def arithmetic(self, a, b, *streams):
        w = self.w
        n = w.size[a]
        if n <= 64:
            return all(w.at(a, i)*w.at(b, i) == sum(w.at(x, i) for x in streams)
                       for i in range(n))
        left, right = self._decompose(a), self._decompose(b)
        if left is None or right is None:
            return None
        target = [(x*y, shared) for x, p in left for y, q in right
                  if (shared := p.intersect(q)) is not None]
        return equal_sum(w, streams, target)

    def _earlier(self, words, pieces, ends, k):
        return super()._earlier(words[:2], pieces[:2], ends, k)

    def _copy_matches(self, words, pieces, source, k):
        # A previous copy of A and B fixes their product. Only compare
        # the two sums, since the individual summands may have changed.
        w = self.w
        terms = []
        for whole, target in zip(words[2:], pieces[2:], strict=True):
            old = w.slice(whole, source, source+k)
            if not w.equal(old, target):
                terms.extend((target, self.maps.image(old, _negate)))
        return not terms or first_nonzero(w, terms) == k
