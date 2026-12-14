"""Verify drifting pulse trains on periodic intervals of the support product."""

from functools import cache
from itertools import product

from idle_history import _check
from local_history_words import Progression
from support_unmarked import Unmarked, UnmarkedVerify


def _difference_runs(a, b, offset, budget):
    """Concatenate lists of positions stored as first, last and gap runs."""
    if b is None or a is None:
        return None
    last = offset+b[1]
    if not a:
        return offset+b[0], last, b[2]
    runs = list(a[2])
    for gap, count in ((offset+b[0]-a[1], 1), *b[2]):
        if runs and runs[-1][0] == gap:
            runs[-1] = gap, count+runs[-1][1]
        else:
            runs.append((gap, count))
            if len(runs) > budget:
                return None
    return a[0], last, tuple(runs)


def _terms(positions):
    start, _, runs = positions
    yield Progression(start, start)
    for gap, count in runs:
        end = start+gap*count
        yield Progression(start+gap, end, gap)
        start = end


def decompose(w, word, tagged, scale):
    """Find a short signed sum of progression indicators, or return None."""
    for q in range(1, scale+1):
        @cache
        def summarize(node, phase, modulus=q):
            if not w.children[node]:
                value = w.value[node]
                return {(phase, value[1] if tagged else value): (0, 0, ())}
            a, b = w.children[node]
            size = w.size[a]
            result = summarize(a, phase).copy()
            for key, positions in summarize(b, (phase+size) % modulus).items():
                result[key] = _difference_runs(result.get(key, ()), positions, size, scale)
            return result

        positions = summarize(word, 0)
        # Allow one arbitrarily complicated letter per phase, using it as
        # the default there. Zero is also available when there is no overflow.
        defaults = {r: v for (r, v), p in positions.items() if p is None}
        if any(p is None and defaults[r] != v for (r, v), p in positions.items()):
            continue
        terms = []
        for r, v in defaults.items():
            end = w.size[word]-1
            if v:
                terms.append((v, Progression(r, end-(end-r) % q, q)))
        for (r, v), p in positions.items():
            diff = v-defaults.get(r, 0)
            if diff:
                terms.extend((diff, ap) for ap in _terms(p))
        return terms
    return None


def intersect(a, b):
    """The pointwise product of two signed progression sums."""
    for (x, p), (y, q) in product(a, b):
        c = p.intersect(q)
        if c is not None:
            yield x*y, c


def certify(w, roots, start, length, scale):
    """Try proving one product-plus-sum by the squared norm."""
    if not length:
        return True
    pieces = []
    for i, root in enumerate(roots):
        part = w.slice(root, start, start+length)
        terms = decompose(w, part, i < 2, scale)
        if terms is None:
            return False
        pieces.append(terms)
    a, b, *others = pieces
    residual = list(intersect(a, b))
    for terms in others:
        residual.extend(terms)
    return not sum(x*ap.count_terms() for x, ap in intersect(residual, residual))


class ProgressionVerify(UnmarkedVerify):
    """On a failed component test try an exact progression certificate."""

    def check_runs(self, get, site, left, right, overlap, flags, final, multi):
        if not site:
            _check(not (overlap or flags or final or multi))
            return
        a = self.records(left, True)
        b = self.records(right, False)

        def fallback(roots, start, length, scale):
            return certify(self.w, roots, start, length, scale)

        _check(any(self.product.certify(self.tag(a, q), self.tag(b, q),
                                        (final, multi), self.scale, fallback=fallback)
                   for q in range(1, self.scale+1)))


class ProgressionCounter(Unmarked):
    verifier = ProgressionVerify
