"""Verify products by choosing a schedule independently on each interval."""

from collections import defaultdict

from rank_flux_multi import phases
from rank_product_alignment import _include_phase, product
from rank_product_sum import ProductSum


class WindowProduct(ProductSum):
    """Certify A B = D + C, with optional views (SA, S(B,D), swap).

    For a swapped view the right summand is C instead of D. Only
    the raw pair (A,B) has to match to reuse a previous calculation.
    """

    def __init__(self, words, scale):
        super().__init__(words, scale)
        self.aligned = 0

    def _validate(self, a, b, d, c, views):
        w = self.w
        image = self.maps.image
        n = w.size[a]
        if any(w.size[x] != n for x in (b, d, c)):
            return False
        for left, right, swap in views:
            if not (
                w.equal(image(left, lambda x: x[1]), a)
                and w.equal(image(right, lambda x: x[1][0]), b)
                and w.equal(image(right, lambda x: x[1][1]), c if swap else d)
                and w.equal(
                    image(left, lambda x: (x[0],)), image(right, lambda x: (x[0],))
                )
            ):
                return False
        return True

    def _align(self, left, right, free):
        w = self.w
        for f in range(1, self.scale + 1):
            if f == 1:
                x, y = left, right
            else:
                x = self.maps.image(phases(w, left, f), _include_phase)
                y = self.maps.image(phases(w, right, f), _include_phase)
            result = product(w, x, y, free, self.scale)
            if result is not None:
                return result
        return None

    def _fallback(self, pieces, views):
        return None

    def certify(self, a, b, d, c, *views):
        """Return True, False or None for a budget overrun.

        A malformed view (different keys or operand projections) fails
        validation. Each call gets its own split budget.
        """
        w = self.w
        if not self._validate(a, b, d, c, views):
            return False
        n = w.size[a]
        if not n:
            return True
        words = a, b, d, c
        charged = defaultdict(list)
        pending = [(0, 1 << (n - 1).bit_length())]
        while pending:
            u, k = pending.pop()
            if u >= n:
                continue
            if u + k <= n:
                pieces = tuple(w.slice(x, u, u + k) for x in words)
                # Search both sides of each earlier split at this size
                # and the preceding k-1 starts of the current block.
                # No assumption about subintervals of certified leaves.
                starts = charged[k]
                # _earlier searches [end-k+1,end). The extra end v+1
                # includes v itself, missed by the two flanking searches.
                ends = [e for v in starts for e in (v, v + 1, v + k) if e]
                if u:
                    ends.append(u)
                source = self._earlier(words, pieces, ends, k)
                if source is not None:
                    if not self._copy_matches(words, pieces, source, k):
                        return False
                    self.copies += 1
                    continue
                answer = self.arithmetic(*pieces)
                if answer is not None:
                    if not answer:
                        return False
                    self.direct += 1
                    continue
                local = tuple((w.slice(left, u, u + k), w.slice(right, u, u + k), swap)
                              for left, right, swap in views)
                for left, right, swap in local:
                    answer = self._align(left, right, pieces[2 if swap else 3])
                    if answer is not None:
                        break
                if answer is None:
                    answer = self._fallback(pieces, local)
                if answer is False:
                    return False
                if answer:
                    self.aligned += 1
                    continue
                if len(starts) >= 1 + 2 * self.scale:
                    return None
                starts.append(u)
                self.splits += 1
            pending.append((u + k // 2, k // 2))
            pending.append((u, k // 2))
        return True
