from unittest import TestCase

from mass_kernel_counter import LiftedWall
from mass_kernel_forward import ForwardWall
from mass_kernel_lift import Segment, transition
from mass_kernel_units import Units
from peak_gap_code import decode
from rank_cover import contacts, step
from snaperz import reference_count
from wall_stacks import Count


def names(table, m):
    todo = [()]
    while todo:
        x = todo.pop()
        yield x
        row = table.label(x)
        if row.cost < m:
            todo.extend(x+(v,) for v in range(row.length(m)))


def rank_mask(n, x, duration):
    """Test all cuts by first contacts and a descending rank scan."""
    prefix = decode((1,)+sum(((0,)*v+(1,) for v in x), ()))
    row = prefix+(1,)
    ranks = tuple(i for i, size in enumerate(row) for _ in range(size))
    free = (1 << n)-2
    tick = result = 0
    j = n-1
    while j:
        if tick >= duration:
            result |= free & (1 << j)
        ranks = step(ranks)
        tick += 1
        mask = contacts(ranks)
        free &= ~mask
        if tick > duration and mask & (1 << j):
            j -= 1
    return result


class ForwardTest(TestCase):
    def test_isolated_walls_and_rank_masks(self):
        raw = Units(2)
        table = ForwardWall(12)
        for m in range(2, 12):
            for x in names(raw, m):
                label = raw.label(x)
                self.assertEqual(label, table.label(x))
                self.assertEqual(raw.outside(m, x), table.outside(m, x))
                if label.cost != m:
                    continue
                choices = []
                mask = 0
                for k, j in table.lifts(m, x):
                    arc = table.reduced.through(j, x[k+1:], x[k])
                    if arc.steps:
                        mask |= 1 << (m-j)
                    choices.append(arc.steps)
                if choices:
                    self.assertEqual(choices[0], max(choices))
                if len(x) == m-2:
                    self.assertEqual(mask, rank_mask(m, x, transition(raw, m, x).ticks))
                start = table.work.lifts
                part = table.jump(m, x)
                self.assertLessEqual(table.work.lifts-start, len(x))
                if part is None:
                    self.assertFalse(mask)
                    continue
                expected = Segment(x)
                for _ in range(part.steps):
                    expected = expected.then(transition(raw, m, expected.end))
                self.assertEqual(part, expected)
                if raw.label(part.end).cost == m:
                    self.assertIsNone(table.jump(m, part.end))

    def test_new_earlier_split(self):
        table = ForwardWall(12)
        x = (0, 1, 2, 0, 7, 0, 15, 0, 1, 2)
        self.assertEqual(list(table.lifts(12, x)), [(9, 2)])
        a = LiftedWall.jump(table, 12, x)
        self.assertEqual(list(table.lifts(12, a.end)), [(6, 5), (9, 2)])
        b = LiftedWall.jump(table, 12, a.end)
        self.assertEqual((a.steps, a.ticks, b.steps, b.ticks), (1, 2, 2, 11))
        self.assertEqual(table.jump(12, x), a.then(b))

    def test_packed(self):
        for cap in (0, 6, 14):
            table = ForwardWall(cap)
            for n in range(1, 31):
                result = table.count(n)
                reference = reference_count(n)
                self.assertEqual(result.period, reference["period"])
                self.assertEqual(result.pulses(n), reference["pulses"])
        self.assertEqual(ForwardWall(14).count(35), Count(201661, 56320, 19586))
