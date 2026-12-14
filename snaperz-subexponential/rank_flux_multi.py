"""Verify multiple discharges using the common schedule of longer episodes."""

from functools import cache

from additive_history import match
from idle_history import _check
from level_history import Check
from rank_visible import FluxVerify, FluxVisible, _masked_last, _multiple, _pair


def _schedule(w, raw):
    """Emit (duration, preceding elapsed gap, initial support) or None per visible run."""

    @cache
    def delay(node):
        # A word of singletons adds a constant to the time since the preceding
        # long episode. Other words reset the clock at least once.
        if not node:
            return 0
        if not w.children[node]:
            (m, gap), _ = w.value[node]
            return gap + 1 if m == 1 else None
        a, b = map(delay, w.children[node])
        return None if a is None or b is None else a + b

    @cache
    def empty(node):
        if not node:
            return 0
        if not w.children[node]:
            return w.letter(None)
        return w.join(*map(empty, w.children[node]))

    @cache
    def visit(node, elapsed):
        skip = delay(node)
        if skip is not None:
            return empty(node), None if elapsed is None else elapsed + skip
        if not w.children[node]:
            (m, gap), u = w.value[node]
            z = -1 if elapsed is None else elapsed + gap
            return w.letter((m, z, u)), 0
        a, b = w.children[node]
        first, elapsed = visit(a, elapsed)
        second, elapsed = visit(b, elapsed)
        return w.join(first, second), elapsed

    return visit(raw, None)[0]


def contexts(w, keys, radius):
    """Add up to radius nonempty keys on each side, leaving singleton slots empty."""
    if not keys or not radius:
        return keys

    @cache
    def ends(node):
        if not w.children[node]:
            key = w.value[node]
            part = () if key is None else (key,)
            return part, part
        a, b = w.children[node]
        first, last = ends(a)
        prefix, suffix = ends(b)
        return (first + prefix)[:radius], (last + suffix)[-radius:]

    @cache
    def visit(node, before, after):
        if not ends(node)[0]:
            return node
        if not w.children[node]:
            return w.letter((before, w.value[node], after))
        a, b = w.children[node]
        x = visit(a, before, (ends(b)[0] + after)[:radius])
        y = visit(b, (before + ends(a)[1])[-radius:], after)
        return w.join(x, y)

    return visit(keys, (), ())


def schedule_contexts(w, visible, long, radius, budget):
    """Keep both neighborhoods, skipping singleton slots only on the long list."""
    return _pair(w, contexts(w, visible, radius), contexts(w, long, radius), budget)


def phases(w, keys, modulus):
    """Include the visible index modulo a public modulus."""
    if modulus == 1 or not keys:
        return keys

    @cache
    def visit(node, phase):
        if not w.children[node]:
            return w.letter((phase, w.value[node]))
        a, b = w.children[node]
        return w.join(visit(a, phase), visit(b, (phase + w.size[a]) % modulus))

    return visit(keys, 0)


def _fixed(w, node, value):
    """Return one value per context, with None for a varying value."""
    result = {}

    @cache
    def visit(i):
        if not i:
            return
        if w.children[i]:
            for child in w.children[i]:
                visit(child)
        else:
            key, data = w.value[i]
            x = value(data)
            if result.setdefault(key, x) != x:
                result[key] = None

    visit(node)
    return result


def conditional(w, keys, absence, multiple_elapsed, final, budget):
    """Test a I = d + q_s I, charging joint predictions only on ambiguous keys.

    Each argument after w is a grammar root except the round budget.
    multiple_elapsed supplies pairs (I,d), and final supplies q_s I.
    """
    left = _pair(w, keys, absence, budget)
    if left is None:
        return None
    right = _pair(w, keys, multiple_elapsed, budget)
    if right is None:
        return None
    fixed_a = _fixed(w, left, lambda a: a)
    fixed_i = _fixed(w, right, lambda pair: pair[0])
    image = Check(w).image

    def residual(item):
        key, (i, _) = item
        return i if fixed_a[key] is None and fixed_i[key] is None else 0

    def left_term(item):
        (key, a), mark = item
        if fixed_a[key] is not None:
            return 0
        return a * (mark if fixed_i[key] is None else fixed_i[key])

    def right_term(item):
        key, (i, d) = item
        c = fixed_a[key]
        return d if c is None else d - c * i

    tagged = _pair(w, left, image(right, residual), budget)
    if tagged is None:
        return None
    target = image(tagged, left_term)
    return match(w, image(right, right_term), final, target).length == w.size[keys]


class MultiVerify(FluxVerify):
    """Try a schedule-based check when the ordinary last-discharge tests give up."""

    def schedule_check(self, left, right, q, d):
        w = self.w
        count = w.size[left.hits]
        if not count:
            return True
        absent = d.visible_absence
        # Tick distances from the previous visible drop give preceding gaps.
        timing = _pair(w, left.visible, left.drops, self.scale)
        lengths = _pair(w, absent, left.hits, self.scale)
        if timing is None or lengths is None:
            return None
        image = Check(w).image
        gaps = self.totals(image(timing, lambda x: (1 - x[0], x[1])))[0]
        spans = _pair(w, image(lengths, sum), gaps, self.scale)
        if spans is None:
            return None
        _check(w.size[right.sends] == count)
        initial = w.join(w.letter(0), w.slice(right.sends, 0, count - 1))
        raw = _pair(w, spans, initial, self.scale)
        if raw is None:
            return None
        long = _schedule(w, raw)
        visible = _pair(w, raw, right.sends, self.scale)
        if visible is None:
            return None
        elapsed = self.totals(right.elapsed)[0]
        amounts = _pair(w, self.image(right.last, _multiple), elapsed, self.scale)
        if amounts is None:
            return None
        final = self.image(q.last, _masked_last)
        radius = 0
        while radius <= self.scale:
            keys = schedule_contexts(w, visible, long, radius, self.scale)
            if keys is not None:
                modulus = 1
                while modulus <= self.scale:
                    result = conditional(
                        w, phases(w, keys, modulus), absent, amounts, final, self.scale
                    )
                    if result is not None:
                        return result
                    modulus *= 2
            radius = max(1, 2 * radius)
        return self.final_fallback(visible, long, absent, amounts, final)

    def final_fallback(self, visible, long, absent, amounts, final) -> bool | None:
        """Return None unless a subclass can decide the remaining check."""

    def last_check(self, left, right, q, d):
        ok = super().last_check(left, right, q, d)
        return self.schedule_check(left, right, q, d) if ok is None else ok


class MultiVisible(FluxVisible):
    verifier = MultiVerify
