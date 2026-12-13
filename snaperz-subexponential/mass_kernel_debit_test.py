from unittest import TestCase

from mass_kernel_debit import DebitWall, Name, Path
from mass_kernel_forward_test import names
from mass_kernel_lift import Segment, transition
from mass_kernel_units import Units
from snaperz import reference_count
from wall_stacks import Count


def decorate(table, digits):
    rows = [table.label(digits[:k]) for k in range(len(digits)+1)]
    return Name(digits, tuple(row.cost for row in rows), tuple(row.span for row in rows))


def clip(x):
    return Name(x.digits, x.birth, tuple(map(min, x.free, x.clocks())))


def expected(table, x, a):
    y = decorate(table, a.end)
    g = []
    for k, (t, u) in enumerate(zip(x.clocks(), y.clocks())):
        assert t <= a.ticks+u
        if t == a.ticks+u:
            assert x.digits[:k] == y.digits[:k]
            g.append(x.free[k])
        else:
            g.append(y.free[k])
    end = Name(y.digits, y.birth, tuple(g))
    return Path(end, a.ticks, a.positive, a.debit, a.steps)


class DebitTest(TestCase):
    def test_all_steps_and_replay(self):
        raw = Units(2)
        table = DebitWall()
        for m in range(2, 12):
            for digits in names(raw, m):
                x = decorate(raw, digits)
                a = transition(raw, m, digits)
                if a.debit:
                    self.assertIsNone(table.step(m, clip(x), a.debit-1))
                for start in (clip(x), x):
                    self.assertEqual(table.step(m, start, a.debit), expected(raw, start, a))
                if x.birth[-1] == m:
                    # Every trial of the rightmost search has no affordable inner pivot.
                    for k in reversed(range(len(digits))):
                        if x.free[k] < tuple(x.clocks())[k]:
                            continue
                        self.assertIsNone(table.choice[digits[k+1:]])
                        if k == table.choice[digits]:
                            break

    def test_runs_and_clipped_powers(self):
        raw = Units(2)
        table = DebitWall()
        for m in range(2, 11):
            for digits in names(raw, m):
                x = decorate(raw, digits)
                if x.birth[-1] != m:
                    continue
                a = Segment(digits)
                for budget in (0, 3, 10, 70):
                    while raw.label(a.end).cost == m:
                        one = transition(raw, m, a.end)
                        if a.debit+one.debit > budget:
                            break
                        a = a.then(one)
                    for start in (clip(x), x):
                        self.assertEqual(table.run(start, budget), expected(raw, start, a))

    def test_packed(self):
        for n in range(1, 31):
            result = DebitWall().count(n)
            reference = reference_count(n)
            self.assertEqual(result.period, reference["period"])
            self.assertEqual(result.pulses(n), reference["pulses"])
        self.assertEqual(DebitWall().count(35), Count(201661, 56320, 19586))
