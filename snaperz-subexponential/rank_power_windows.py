"""Filter by common episode contexts before comparing nested power products."""

from functools import cache, partial
from operator import mul

from rank_flux_multi import contexts
from rank_power_sum import power_sum
from rank_product_windows import WindowProduct
from rank_window_visible import WindowVerify, WindowVisible


def _partition(w, node, modulus):
    """Split (color, value) by color and index modulo modulus in list order."""
    @cache
    def visit(x, phase):
        if not w.children[x]:
            color, value = w.value[x]
            return {(phase, color): w.letter(value)}
        a, b = w.children[x]
        out = visit(a, phase).copy()
        for key, word in visit(b, (phase + w.size[a]) % modulus).items():
            out[key] = w.join(out.get(key, 0), word)
        return out

    result = visit(node, 0)
    visit.cache_clear()
    return result


def episode_key(schedule, swap):
    """Only fields shared by the two visible schedules, in the same order."""
    (((m, z), other), _) = schedule
    return (z, other, m > 1) if swap else (z, m > 1, other)


class PowerWindowProduct(WindowProduct):
    """Keep schedule checks and add independent powers within each class."""

    def __init__(self, words, scale, depth=2, width=None, key=None):
        super().__init__(words, scale)
        self.depth = depth
        self.width = scale if width is None else width
        self.key = key
        self.parsed = 0
        self.filtered = 0

    def _colored(self, views):
        if self.key is None:
            return
        forward = next(((x, y) for x, y, swap in views if not swap), None)
        mirror = next((y for _, y, swap in views if swap), None)
        if forward is None or mirror is None:
            return

        def annotate(node, swap):
            return self.maps.image(node, lambda x: (self.key(x[0], swap), x[1]))

        left, right = forward
        x, y, z = annotate(left, False), annotate(right, False), annotate(mirror, True)
        image = self.maps.image
        if not self.w.equal(image(x, _key), image(z, _key)):
            return
        roots = x, image(y, _first), image(y, _last), image(z, _last)
        yield roots
        for radius in range(1, self.scale + 1):
            yield tuple(image(contexts(self.w, word, radius), _context) for word in roots)

    def _powers(self, a, b, d, c):
        result = power_sum(self.w, (a, b), mul, (d, c), self.depth, self.width)
        if result is not None:
            self.parsed += 1
        return result

    def _groups(self, groups):
        for pieces in groups:
            result = self.arithmetic(*pieces)
            if result is None:
                result = self._powers(*pieces)
            if result is not True:
                return result
        self.filtered += 1
        return True

    def _fallback(self, pieces, views):
        answer = self._powers(*pieces)
        if answer is not None:
            return answer
        for roots in self._colored(views):
            for modulus in range(1, self.scale + 1):
                parts = [_partition(self.w, x, modulus) for x in roots]
                answer = self._groups(tuple(p[label] for p in parts) for label in parts[0])
                if answer is not None:
                    return answer
        return None


def _key(x):
    return (x[0],)


def _first(x):
    return x[0], x[1][0]


def _last(x):
    return x[0], x[1][1]


def _context(x):
    before, (key, value), after = x
    return (tuple(k for k, _ in before), key, tuple(k for k, _ in after)), value


class PowerWindowVisible(WindowVisible):
    """Exact packed counter. No parse trees or schedules are supplied."""

    def __init__(self, depth=2, width=None):
        if type(depth) is not int or depth < 0:
            raise ValueError("use a nonnegative nesting depth")
        if width is not None and (type(width) is not int or width < 1):
            raise ValueError("use a positive power width")
        self.depth = depth
        self.width = width

    def verifier(self, words, n):
        verify = WindowVerify(words, n)
        verify.scanner = partial(
            PowerWindowProduct, depth=self.depth, width=self.width, key=episode_key
        )
        return verify
