"""Certify disjoint positions on two compressed words with a common projection."""

from level_history import Check


def symbol(letter):
    return letter[0]


def _bin(w, word, start, k, margin):
    """Round a length-k window down in the smallest rule containing its margins."""
    while w.children[word]:
        left, right = w.children[word]
        size = w.size[left]
        if start+k+margin <= size:
            word = left
        elif start-margin >= size:
            word, start = right, start-size
        else:
            break
    return word, start-start % k


class Separation(Check):
    """A positive answer proves disjointness. A negative one can be inconclusive.

    Each letter is a pair (shared symbol, Boolean mark). Bound the cost by
    the grammar sizes, logarithm of length and the numerical scale parameter.
    """

    def __init__(self, words):
        super().__init__(words)
        self.groups = 0
        self.marks = {0: frozenset()}

    def _marks(self, word):
        if word not in self.marks:
            w = self.w
            if w.children[word]:
                a, b = w.children[word]
                self.marks[word] = self._marks(a) | self._marks(b)
            else:
                letter, hit = w.value[word]
                self.marks[word] = frozenset((letter,)) if hit else frozenset()
        return self.marks[word]

    def _possible(self, left, a, right, b, k, radius):
        """Check for a common neighborhood somewhere in the two bins."""
        w = self.w
        size = 1 if k == 1 else 2*k
        hits = self._marks(w.slice(left, a, a+size))
        if not hits or hits.isdisjoint(self._marks(w.slice(right, b, b+size))):
            return False
        x = self.image(left, symbol)
        y = self.image(right, symbol)
        pattern = w.slice(x, a-radius, a+radius+1)
        return w.near(pattern, y, b-radius-size+1, b-radius+size-1) is not None

    def certify(self, left, right, scale):
        """Check common symbols and rule out any simultaneous marks."""
        if type(scale) is not int or scale < 1:
            raise ValueError("positive integral scale required")
        w = self.w
        if not w.equal(self.image(left, symbol), self.image(right, symbol)):
            return False
        if self._marks(left).isdisjoint(self._marks(right)):
            return True
        n = w.size[left]
        if not n:
            return True

        # Use the same rule pairs throughout this check. Each descent halves
        # the width, so seeing a key a second time means its first test passed.
        seen = set()
        windows = [(0, 1 << (n-1).bit_length())]
        while windows:
            start, k = windows.pop()
            if start >= n:
                continue
            if k == 1:
                if w.at(left, start)[1] and w.at(right, start)[1]:
                    return False
                continue
            if start < 40*scale*k or start+k+40*scale*k > n:
                windows.append((start+k//2, k//2))
                windows.append((start, k//2))
                continue

            pending = [(left, start, right, start, k)]
            while pending:
                x, a, y, b, width = pending.pop()
                margin = 40*scale*width
                x, a = _bin(w, x, a, width, margin)
                y, b = _bin(w, y, b, width, margin)
                key = x, a, y, b, width
                if key in seen:
                    continue
                seen.add(key)
                self.groups += 1
                if not self._possible(x, a, y, b, width, 32*scale*width):
                    continue
                if width == 1:
                    return False
                half = width//2
                for i in range(4):
                    for j in range(4):
                        pending.append((x, a+i*half, y, b+j*half, half))
        return True
