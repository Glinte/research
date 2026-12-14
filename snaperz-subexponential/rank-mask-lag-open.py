"""Two pulse periods on the reflected open strip. See rank-mask-lag-open.md."""

from rank_mask_diagonals import minimum
from rank_mask_open import Strip
from rank_strip_entropy import collisions


class PulseStrip(Strip):
    @property
    def product(self):
        return self.size * (self.size + 1)

    @property
    def period(self):
        return 80 * self.product

    def bit(self, i):
        a = i % (8 * self.product)
        if self.product <= a < 3 * self.product:
            return a % self.size == 0
        if 5 * self.product <= a < 7 * self.product:
            return a % (self.size + 1) == 0
        return False


def check(r=4):
    model = PulseStrip(r)
    mask = [collisions(model.row(t)) for t in range(model.period)]
    p = model.size
    k = model.product
    for j in (2 * r, 4 * r, 6 * r):
        z = model.theta + j
        h = [0] * (4 * model.period // 10)
        for t, m in enumerate(mask):
            q, _, d = model.coordinates(j, t)
            assert bool((m >> j) & 1) == (d >= 2)
            if d >= 2:
                continue
            index = 2 * q + d - z
            value = minimum(mask, j, t, r)
            h[index % len(h)] = value
            assert value == (model.gap(q - 1) - 2 if not d else 0)
            mate = model.prefix(j, t) - t - model.n
            u, _, e = model.coordinates(j, mate)
            assert 2 * u + e - z == -index
            assert model.flux(j, t) == (model.gap(u - 1) - 2 if not e else 0)
        pairs = set()
        currents = set()
        masks = set()
        for a in range(k + 8 * r, 2 * k + 8 * r):
            t = 10 * a + 1 - j
            i = 4 * a + 2 - z
            pairs.add(tuple((h[i + s], h[-i - s]) for s in range(4 * (p + 1))))
            currents.add(tuple(model.flux(j, t + s) for s in range(10 * (p + 1))))
            masks.add(
                tuple(
                    ((mask[t + s] >> j) & 1, (mask[-t - s] >> j) & 1)
                    for s in range(10 * (p + 1))
                )
            )
        assert len(pairs) == len(currents) == len(masks) == k


if __name__ == "__main__":
    check()
