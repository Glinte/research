"""Check both visible-episode products without predicting right support at birth."""

from idle_history import _check
from rank_flux_multi import _schedule
from rank_product_alignment import AlignedVerify, AlignedVisible
from rank_product_windows import WindowProduct
from rank_visible import _masked_last, _multiple, _pair


def _long(duration):
    return int(duration > 1)


def _gap(tick):
    visible, drop = tick
    return 1 - visible, drop


def _effective(item):
    (u, transfer), multiple = item
    return multiple if u and transfer else 1


class WindowVerify(AlignedVerify):
    """Use each of the two reflected durations separately on the same list."""

    scanner = WindowProduct

    def _pair(self, x, y):
        return _pair(self.w, x, y, self.scale)

    def _key(self, durations, gaps, other):
        # The second schedule skips singleton durations. Its extra bit is
        # the opposite length test, available in both readings.
        span = self._pair(durations, gaps)
        if span is None:
            return None
        raw = self._pair(span, self.image(other, _long))
        if raw is None:
            return None
        return self._pair(raw, _schedule(self.w, raw))

    def _inputs(self, right, q):
        timing = self._pair(right.visible, right.drops)
        if timing is None:
            return None
        m = self.totals(timing)[0]
        gaps = self.totals(self.image(timing, _gap))[0]
        mirror = self.totals(q.weights)[0]
        return m, gaps, mirror

    def _products(self, right, q, a, b, d, c):
        inputs = self._inputs(right, q)
        if inputs is None:
            return None
        m, gaps, mirror = inputs
        views = []
        for duration, other, term, swap in (
            (m, mirror, d, False),
            (mirror, m, c, True),
        ):
            keys = self._key(duration, gaps, other)
            pair = self._pair(b, term)
            if keys is None or pair is None:
                return None
            left = self._pair(keys, a)
            annotated = self._pair(keys, pair)
            if left is None or annotated is None:
                return None
            views.append((left, annotated, swap))
        return self.scanner(self.w, self.scale).certify(a, b, d, c, *views)

    def _initial(self, sends):
        w = self.w
        return w.join(w.letter(0), w.slice(sends, 0, w.size[sends] - 1))

    def gap_check(self, gaps, tape, right, q):
        result = super().gap_check(gaps, tape, right, q)
        if result is not None:
            return result
        w = self.w
        n = w.size[right.sends]
        _check(w.size[gaps] == n + 1)
        if not n:
            return True
        # The final gap may precede a visible episode still in progress.
        if w.at(gaps, n) and w.at(right.sends, n - 1):
            return False
        hidden = w.slice(gaps, 0, n)
        initial = self._initial(right.sends)
        zero = self.constant(0, n)
        return self._products(right, q, hidden, initial, zero, zero)

    def last_check(self, left, right, q, d):
        result = super().last_check(left, right, q, d)
        if result is not None:
            return result
        if not self.w.size[right.sends]:
            return True
        support = self._pair(self._initial(right.sends), right.sends)
        if support is None:
            return None
        flags = self._pair(support, self.image(right.last, _multiple))
        if flags is None:
            return None
        return self._products(
            right,
            q,
            d.visible_absence,
            self.image(flags, _effective),
            self.totals(right.elapsed)[0],
            self.image(q.last, _masked_last),
        )


class WindowVisible(AlignedVisible):
    verifier = WindowVerify
