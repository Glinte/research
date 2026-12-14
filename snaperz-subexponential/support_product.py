"""Certify a product plus a sum on separate compressed words.

The product operands have letters (common key, integer). The remaining
operands have integer letters. See support-product.md for the scale test.
"""

from itertools import product

from carry_return_linear import _field_update, first_nonzero
from level_history import Check
from rank_alignment import _bin, symbol


def _template(w, word, start, k, margin, width):
    """Smallest containing rule, rounded position and residual translation."""
    while w.children[word]:
        left, right = w.children[word]
        size = w.size[left]
        if start+k+margin <= size:
            word = left
        elif size <= start-margin:
            start -= size
            word = right
        else:
            break
    block, shift = divmod(start, width)
    return (word, block), shift


def _negate(x):
    return -x


def _left(x, y):
    return (x[0], y[0]), y[1]


def _both(x, y):
    return (*x[0], y[0][1]), x[1]


class Product(Check):
    """True proves the identity. False includes inconclusive scale tests."""

    def __init__(self, words):
        super().__init__(words)
        self.summaries = {}
        self.visits = self.skips = self.tests = self.bins = 0

    def _values(self, x):
        """For each key, its only value or None if at least two occur."""
        if x not in self.summaries:
            w = self.w
            if w.children[x]:
                a, b = w.children[x]
                seen = self._values(a).copy()
                for key, value in self._values(b).items():
                    seen[key] = value if seen.get(key, value) == value else None
            else:
                key, value = w.value[x]
                seen = {key: value}
            self.summaries[x] = seen
        return self.summaries[x]

    def _context(self, word):
        w = self.w
        sentinel = w.letter((None, 0))
        padded = w.join(sentinel, w.join(word, sentinel))
        return self.image(self.image(padded, _left, pairs=True), _both, pairs=True)

    def _possible(self, bins, width, scale):
        """Could two left and two right values differ at one common key?"""
        w = self.w
        size = width if width == 1 else 2*width
        a, b, c, d = (self._values(w.slice(x, j, j+size)) for x, j in bins)
        if not any((a[t] is None or a[t] != b[t]) and
                   (c[t] is None or c[t] != d[t])
                   for t in a.keys() & b.keys() & c.keys() & d.keys()):
            return False
        radius = 32*scale*width
        x, start = bins[0]
        pattern = w.slice(self.image(x, symbol), start-radius, start+radius+1)
        for word, offset in bins[1:]:
            text = self.image(word, symbol)
            if w.near(pattern, text, offset-radius-size+1, offset-radius+size-1) is None:
                return False
        return True

    def _stable(self, left, right, start, k, scale):
        """Certify one constant operand per equal-neighborhood class."""
        self.tests += 1
        w = self.w
        # A short context often separates all the variable phases inside
        # this particular window, even if the global test failed.
        lo, hi = start-2*k, start+6*k
        x, y = left, right
        for _ in range(2):
            x, y = self._context(x), self._context(y)
        a = self._values(w.slice(x, lo, hi))
        b = self._values(w.slice(y, lo, hi))
        if all(a[t] is not None or b[t] is not None for t in a):
            return True
        if k <= 32:
            # Compare a bounded number of exact neighborhoods directly.
            classes = {}
            s = self.image(left, symbol)
            radius = 300*scale*k
            for t in range(lo, hi):
                key = w.slice(s, t-radius, t+radius+1)
                same = next((x for x in classes if w.equal(x, key)), key)
                a, b = classes.setdefault(same, (set(), set()))
                a.add(w.at(left, t)[1])
                b.add(w.at(right, t)[1])
                if len(a) > 1 and len(b) > 1:
                    return False
            return True
        seen = set()

        def visit(nodes, width):
            bins = tuple(_bin(w, x, j, width, 40*scale*width) for x, j in nodes)
            key = width, bins
            if key in seen:
                return True
            seen.add(key)
            self.bins += 1
            if not self._possible(bins, width, scale):
                return True
            if width == 1:
                return False
            half = width//2
            choices = [[(x, j+part*half) for part in range(4)] for x, j in bins]
            return all(visit(child, half) for child in product(*choices))

        nodes = [(word, start-2*k) for word in (left, left, right, right)]
        return visit(nodes, 8*k)

    def certify(self, left, right, terms=(), scale=1, *, fallback=None):
        """Certify A*B + sum(terms) = 0 everywhere with identical key words.

        A fallback may prove the identity directly on one inconclusive
        interval. Such a proof never contributes a row to the sum basis.
        """
        if type(scale) is not int or scale < 1:
            raise ValueError('positive integral scale required')
        w = self.w
        roots = left, right, *terms
        n = w.size[left]
        if any(w.size[x] != n for x in roots):
            return False
        if not w.equal(self.image(left, symbol), self.image(right, symbol)):
            return False
        if not n:
            return True
        if n <= 2048:
            return all(w.at(left, j)[1]*w.at(right, j)[1] +
                       sum(w.at(z, j) for z in roots[2:]) == 0 for j in range(n))
        if fallback and fallback(roots, 0, n, scale):
            return True
        x, y = left, right
        for radius in range(2):
            if radius:
                x, y = self._context(x), self._context(y)
            a, b = self._values(x), self._values(y)
            if any(a[t] is None and b[t] is None for t in a):
                continue
            local = Check(w)
            x = local.image(x, lambda z, b=b: z[1]*(b[z[0]] or 0))
            y = local.image(y, lambda z, a=a, b=b: z[1]*a[z[0]] if b[z[0]] is None else 0)
            if len(roots) == 4:
                for i, j in ((2, 3), (3, 2)):
                    if w.equal(x, self.image(roots[i], _negate)):
                        return w.equal(y, self.image(roots[j], _negate))
            return first_nonzero(w, (x, y, *roots[2:])) == n
        r = len(roots)
        bases, origins, certified, local = {}, {}, set(), {}
        stack = [(0, 1 << n.bit_length())]
        while stack:
            u, k = stack.pop()
            if u >= n:
                continue
            self.visits += 1
            if k == 1:
                x = w.at(left, u)[1]
                y = w.at(right, u)[1]
                if x*y + sum(w.at(z, u) for z in roots[2:]):
                    return False
                continue
            skip = False
            for margin in (2*k, 512*scale*k):
                if u < margin or u+k+margin > n:
                    break
                width = (k+r-1)//r
                parts = [_template(w, x, u, k, margin, width) for x in roots]
                keys, offsets = zip(*parts)
                group = k, margin, (u//k) % 2, keys
                shift = offsets[1]-offsets[0]
                origin, first = origins.setdefault(group, (u, shift))
                if shift != first and group not in certified:
                    if margin == 2*k:
                        if group not in local:
                            lo, hi = origin-2*k, origin+3*k
                            av = self._values(w.slice(left, lo, hi))
                            bv = self._values(w.slice(right, lo, hi))
                            local[group] = all(av[t] is not None or bv[t] is not None
                                               for t in av)
                        if not local[group]:
                            continue
                    elif not self._stable(left, right, origin, k, scale):
                        if fallback and fallback(roots, u, k, scale):
                            skip = True
                            break
                        return False
                    certified.add(group)
                skip = not _field_update(bases, group, offsets, False)
                break
            if skip:
                self.skips += 1
            else:
                stack.append((u+k//2, k//2))
                stack.append((u, k//2))
        return True
