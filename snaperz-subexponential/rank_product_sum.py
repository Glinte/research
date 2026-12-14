"""Compare a sum of compressed words with progression or product targets."""

from functools import cache

from carry_return_linear import _field_update, _minor, _template, first_nonzero
from level_history import Check
from local_history_words import Progression
from rank_progressions import terms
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


def _shifts(start, row, basis, origins):
    """Signed weights and source starts in a dependent-row identity."""
    rows, columns = basis
    det = _minor(rows, columns, False)
    degree = max(det)

    def shifted(u, poly, sign):
        for exponent, coefficient in poly.items():
            yield sign*coefficient, u+exponent-degree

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

    def at(u):
        return sum(x for x, p in target if p.clip(u, u) is not None)

    def residual(k, shifts):
        return _zero((c*value, part) for c, u in shifts for value, p in target
                     if (part := p.shift(-u).clip(0, k-1)) is not None)

    return equal_target(w, streams, at, residual)


def equal_target(w, streams, at, residual):
    """Compare equal-length grammar streams' sum with an implicit target.

    at(u) reads one target letter. residual(k, shifts) tests whether the
    weighted sum of k-letter target slices given by (weight, start) is zero.
    """
    r = len(streams)
    length = w.size[streams[0]]
    bases, origins = {}, {}
    pending = [(0, 1 << length.bit_length())]
    while pending:
        u, k = pending.pop()
        if u >= length:
            continue
        if k == 1:
            if at(u) != sum(w.at(word, u) for word in streams):
                return False
            continue
        if u >= k and u+2*k <= length:
            width = (k-1)//r+1
            templates, row = zip(*(_template(w, x, u, k, width) for x in streams))
            key = k, (u//k) % 2, templates
            if not _field_update(bases, key, row, False):
                if not residual(k, _shifts(u, row, bases[key], origins[key])):
                    return False
                continue
            origins.setdefault(key, []).append(u)
        pending.append((u+k//2, k//2))
        pending.append((u, k//2))
    return True


def _negate(x):
    return -x


def _exceptions(group, scale):
    """Find a default with at most scale exceptions in one residue."""
    sizes = [scale+1 if hits is None else 1+sum(c for _, c in hits[2])
             for _, hits in group]
    top = max(sizes)
    if sum(sizes)-top > scale:
        return None
    default = group[sizes.index(top)][0]
    return default, [(v-default, i) for v, hits in group if v != default
                     for p in terms(hits) for i in range(p.first, p.last+1, p.step)]


def _scaled(w, word, coefficients):
    """Multiply by a short periodic list of coefficients."""
    q = len(coefficients)

    @cache
    def visit(node, phase):
        if not w.children[node]:
            return w.letter(w.value[node]*coefficients[phase])
        a, b = w.children[node]
        return w.join(visit(a, phase), visit(b, (phase+w.size[a]) % q))

    return visit(word, 0)


def _product(left, right):
    return [(x*y, shared) for x, p in left for y, q in right
            if (shared := p.intersect(q)) is not None]


def _weights(group, residue):
    expansion = _expand(group, residue)
    if expansion is not None:
        return [(v*s, p) for v, s, p in expansion if v]
    return None


class ProductSum(Relation):
    """Verify A*B=sum(streams), charging only difficult factors of (A,B)."""

    def __init__(self, words, scale):
        super().__init__(words, scale, None)
        self.maps = Check(words)

    def _classes(self, node, q):
        classes = {}
        for (r, value), hits in self.positions(node, q).items():
            classes.setdefault(r, []).append((value, hits))
        return classes

    def _decompose(self, node):
        n = self.w.size[node]
        for q in range(1, self.scale+1):
            result = []
            for r, group in self._classes(node, q).items():
                full = Progression(r, r+q*((n-1-r)//q), q)
                expansion = _weights(group, full)
                if expansion is None:
                    break
                result.extend(expansion)
            else:
                return result
        return None

    def _mixed(self, a, b, streams):
        # A near-constant residue allows arbitrary letters opposite it.
        w = self.w
        n = w.size[a]
        for q in range(1, self.scale+1):
            left, right = self._classes(a, q), self._classes(b, q)
            ca, cb = [0]*q, [0]*q
            target = []
            for r in left:
                for group, other, coefficients in ((left[r], b, cb), (right[r], a, ca)):
                    sparse = _exceptions(group, self.scale)
                    if sparse is not None:
                        default, changes = sparse
                        coefficients[r] = -default
                        target.extend((d*w.at(other, i), Progression(i, i)) for d, i in changes)
                        break
                else:
                    full = Progression(r, r+q*((n-1-r)//q), q)
                    x, y = _weights(left[r], full), _weights(right[r], full)
                    if x is None or y is None:
                        break
                    target.extend(_product(x, y))
            else:
                extra = [_scaled(w, word, c) for word, c in ((a, ca), (b, cb)) if any(c)]
                return equal_sum(w, (*streams, *extra), target)
        return None

    def arithmetic(self, a, b, *streams):
        w = self.w
        n = w.size[a]
        if n <= 64:
            return all(w.at(a, i)*w.at(b, i) == sum(w.at(x, i) for x in streams)
                       for i in range(n))
        left, right = self._decompose(a), self._decompose(b)
        if left is None or right is None:
            return self._mixed(a, b, streams)
        return equal_sum(w, streams, _product(left, right))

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
