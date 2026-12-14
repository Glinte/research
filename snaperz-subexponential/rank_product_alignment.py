"""Check a product against two summands using local repetitions of a shared word."""

from collections import defaultdict

from carry_return_linear import _field_update, _minor, _template
from level_history import Check
from rank_alignment_four import consistent
from rank_flux_multi import MultiVerify, MultiVisible, phases
from rank_visible import _pair


def _corners(row, basis):
    """Signed products left over after applying the linear row identity."""
    rows, columns = basis
    det = _minor(rows, columns, False)
    degree = max(det)
    result = defaultdict(int)

    def add(offsets, polynomial, sign):
        for power, weight in polynomial.items():
            pos = power - degree
            result[pos + offsets[0], pos + offsets[1]] += sign * weight

    add(row, det, 1)
    for j in range(len(rows)):
        trial = rows[:j] + (row,) + rows[j + 1 :]
        add(rows[j], _minor(trial, columns, False), -1)
    return {(x, y) for (x, y), weight in result.items() if weight}


def _components(corners):
    """Connect pairs sharing either endpoint, with distinct left and right axes."""
    unseen = set(corners)
    while unseen:
        part = [unseen.pop()]
        for x, y in part:
            other = {(i, j) for i, j in unseen if x == i or y == j}
            unseen.difference_update(other)
            part.extend(sorted(other))
        yield part


def _value(item):
    key, (b, _) = item
    return key, b


def _key(item):
    return (item[0],)


def _certificate(w, left, right, u, k, row, basis, scale):
    for part in _components(_corners(row, basis)):
        x0, y0 = part[0]

        def take(node, offset):
            return w.slice(node, u + offset, u + offset + k)

        # Each component has zero row and column sums. Subtract the first
        # corner's A and B values before multiplying every remaining pair.
        a = take(left, x0 - row[0])
        b = take(right, y0 - row[1])
        for x, y in part[1:]:
            if x == x0 or y == y0:
                continue
            if not consistent(
                w, a, take(left, x - row[0]), b, take(right, y - row[1]), scale
            ):
                return False
    return True


def product(w, left, right, final, scale):
    """Test a*b=d+c on (S,a), (S,(b,d)) and c. None means inconclusive."""
    if type(scale) is not int or scale < 1:
        raise ValueError("positive integral scale required")
    image = Check(w).image
    n = w.size[left]
    if w.size[final] != n or not w.equal(image(left, _key), image(right, _key)):
        return False
    b = image(right, _value)
    bases = {}
    pending = [(0, 1 << n.bit_length())]
    while pending:
        u, k = pending.pop()
        if u >= n:
            continue
        if k == 1:
            a = w.at(left, u)[1]
            value, d = w.at(right, u)[1]
            if a * value != d + w.at(final, u):
                return False
            continue
        margin = (4 * scale + 4) * k
        if margin <= u and u + 2 * margin <= n:
            width = (k + 2) // 3
            templates, row = zip(
                *(_template(w, node, u, margin, width) for node in (left, right, final))
            )
            key = (k, (u // k) % 2, templates)
            if not _field_update(bases, key, row, False):
                if not _certificate(w, left, b, u, k, row, bases[key], scale):
                    return None
                continue
        pending.append((u + k // 2, k // 2))
        pending.append((u, k // 2))
    return True


def _effective(item):
    key, (flag, elapsed) = item
    ((_, initial), transfer), _ = key
    # A sole discharge with either support absent has no initial delay.
    return key, (flag if initial and transfer else 1, elapsed)


def _include_phase(item):
    phase, (key, value) = item
    return (phase, key), value


class AlignedVerify(MultiVerify):
    def final_fallback(self, visible, long, absent, amounts, final):
        w = self.w
        keys = _pair(w, visible, long, self.scale)
        if keys is None:
            return None
        a = _pair(w, keys, absent, self.scale)
        b = _pair(w, keys, amounts, self.scale)
        if a is None or b is None:
            return None
        right = self.image(b, _effective)
        # Try short periods and small margins before spending the full budget.
        modulus = 1
        while modulus <= self.scale:
            if modulus == 1:
                x, y = a, right
            else:
                x = self.image(phases(w, a, modulus), _include_phase)
                y = self.image(phases(w, right, modulus), _include_phase)
            scale = 1
            while scale <= self.scale:
                answer = product(w, x, y, final, scale)
                if answer is not None:
                    return answer
                scale *= 2
            modulus *= 2
        return None


class AlignedVisible(MultiVisible):
    verifier = AlignedVerify
