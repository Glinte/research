"""Certify a pointwise disjunction of equalities on four compressed words."""

from itertools import product

from level_history import Check
from rank_alignment import _bin


def _symbol(letter):
    # Check.image treats None as a deletion. A shared symbol can itself be None.
    return (letter[0],)


_MIXED = object()


class Four(Check):
    """Keep the original grammar rules as coordinates for the four bins."""

    def __init__(self, words):
        super().__init__(words)
        self.groups = 0
        self.values = {0: {}}
        self.mismatches = {}
        self.searches = {}
        self.bins = {}
        self.signatures = {}
        self.names = {}
        self.samples = {}

    def _values(self, word):
        """For each symbol, its single value or a flag for at least two."""
        if word not in self.values:
            w = self.w
            if w.children[word]:
                left, right = w.children[word]
                result = self._values(left).copy()
                for s, v in self._values(right).items():
                    if result.get(s, v) != v:
                        v = _MIXED
                    result[s] = v
            else:
                s, v = w.value[word]
                result = {s: v}
            self.values[word] = result
        return self.values[word]

    def _different(self, x, y):
        """Symbols allowing a mismatch at independently chosen positions."""
        key = x, y
        if key not in self.mismatches:
            a, b = self._values(x), self._values(y)
            self.mismatches[key] = frozenset(
                s
                for s in a.keys() & b.keys()
                if a[s] is _MIXED or b[s] is _MIXED or a[s] != b[s]
            )
        return self.mismatches[key]

    def _possible(self, a0, a1, b0, b1):
        a = self._different(a0, a1)
        return bool(a) and not a.isdisjoint(self._different(b0, b1))

    def _match(self, first, other, size, radius):
        key = first, other, size, radius
        if key not in self.searches:
            w = self.w
            x, a = first
            y, b = other
            pat = w.slice(self.image(x, _symbol), a - radius, a + radius + 1)
            lo = b - radius - size + 1
            hi = b - radius + size - 1
            matches = w.near(pat, self.image(y, _symbol), lo, hi)
            self.searches[key] = matches and matches.shift(radius - b)
        return self.searches[key]

    def _round(self, x, a, k, scale):
        key = x, a, k, scale
        if key not in self.bins:
            self.bins[key] = _bin(self.w, x, a, k, 40 * scale * k)
        return self.bins[key]

    def _signature(self, item, k, scale):
        """Share successful bins with identical letters and projected margins."""
        key = item, k, scale
        if key not in self.signatures:
            w = self.w
            x, a = item
            stop = a + (1 if k == 1 else 2 * k)
            margin = 34 * scale * k
            self.signatures[key] = (
                self._name(w.slice(x, a, stop)),
                self._name(w.slice(self.image(x, _symbol), a - margin, stop + margin)),
            )
        return self.signatures[key]

    def _name(self, word):
        if word not in self.names:
            w = self.w
            samples = self.samples.setdefault((w.size[word], w.at(word, 0)), [])
            name = next((y for y in samples if w.equal(word, y)), word)
            if name == word and len(samples) < 8:
                samples.append(word)
            self.names[word] = name
        return self.names[word]

    def certify(self, a0, a1, b0, b1, scale):
        """True certifies equality on at least one pair at every index."""
        if type(scale) is not int or scale < 1:
            raise ValueError("positive integral scale required")
        w = self.w
        shared = self.image(a0, _symbol)
        if any(not w.equal(shared, self.image(x, _symbol)) for x in (a1, b0, b1)):
            return False
        if w.equal(a0, a1) or w.equal(b0, b1) or not self._possible(a0, a1, b0, b1):
            return True

        # Only the outer bisection works in actual aligned coordinates.
        words = a0, a1, b0, b1
        n = w.size[a0]
        seen = set()
        windows = [(0, 1 << (n - 1).bit_length())]
        while windows:
            start, k = windows.pop()
            if start >= n:
                continue
            if k == 1:
                if w.at(a0, start) != w.at(a1, start) and w.at(b0, start) != w.at(
                    b1, start
                ):
                    return False
                continue
            if start < 40 * scale * k or start + k + 40 * scale * k > n:
                windows.append((start + k // 2, k // 2))
                windows.append((start, k // 2))
                continue

            pending = [(k, tuple(self._round(x, start, k, scale) for x in words))]
            while pending:
                width, bins = pending.pop()
                key = tuple(self._signature(b, width, scale) for b in bins)
                if key in seen:
                    continue
                seen.add(key)
                self.groups += 1
                size = 1 if width == 1 else 2 * width
                if not self._possible(*(word for word, _ in key)):
                    continue
                radius = 32 * scale * width
                shifts = [self._match(bins[0], b, size, radius) for b in bins[1:]]
                if not all(shifts):
                    continue
                if width == 1:
                    return False
                half = width // 2
                children = [
                    [self._round(x, a + i * half, half, scale) for i in range(4)]
                    for x, a in bins
                ]
                for i, first in enumerate(children[0]):
                    # Restrict *unrounded* children by their possible offsets
                    # from the first child before recursing on rounded bins.
                    choices = [
                        [
                            child
                            for j, child in enumerate(group)
                            if shifts_here.clip(
                                (j - i - 1) * half + 1, (j - i + 1) * half - 1
                            )
                        ]
                        for shifts_here, group in zip(shifts, children[1:], strict=True)
                    ]
                    pending.extend((half, (first, *rest)) for rest in product(*choices))
        return True


def consistent(w, a0, a1, b0, b1, scale):
    """Certify equal shared symbols and (a0 == a1 or b0 == b1) pointwise.

    Each grammar letter is a pair (shared symbol, value). A negative answer
    can be inconclusive. Equal shared words with no four-position witness
    in any local-shift component at the given scale always pass.
    """
    return Four(w).certify(a0, a1, b0, b1, scale)
