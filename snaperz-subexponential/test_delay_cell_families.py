import unittest

from bounded_three import _chi
from cubic_boolean_invariants import second_color
from delay_cell_families import (CAPACITY_RECEIVER, DelayFamily,
                                ReceiverBudgetExceeded, capacity_family,
                                delay_value, input_flux, normalize_value)
from sector_cap_five_witnesses import HEAD
from scalar_counter import _advance


class DelayCellTests(unittest.TestCase):
    def test_pulse_normalization_and_six_step_head_exclusion(self):
        for amplitude in range(1, 21):
            for idle in range(1, 21):
                period = amplitude+idle+1
                dense = period-2
                for phase in range(period):
                    incoming = -amplitude if phase == 0 else int(phase <= amplitude)
                    right = delay_value(dense, phase-1)
                    pair = [normalize_value(amplitude, idle, phase)+incoming, right]
                    _advance(pair)
                    self.assertEqual(pair[0], normalize_value(amplitude, idle, phase+1))
                    self.assertEqual(pair[1]-right, input_flux(dense, phase-1))
        for phase, head in enumerate(HEAD):
            prefix = head+(normalize_value(2, 3, phase-4),)
            self.assertEqual(second_color(prefix), 1)

    def test_leading_delay_prefix_has_foreign_color(self):
        for amplitude in range(1, 101):
            period = amplitude+2
            for phase in range(period):
                prefix = (period-phase, 0 if phase == 0 else period-1,
                          delay_value(amplitude, phase))
                self.assertEqual(_chi(*prefix), 1)

    def test_local_signal_shift_at_all_phases(self):
        for amplitude in range(1, 101):
            period = amplitude+2
            for time in range(period):
                # The next cell has the shifted delay profile, so it
                # satisfies the demanded neighbour at the pull phase.
                left = delay_value(amplitude, time)+input_flux(amplitude, time)
                right = delay_value(amplitude, time-1)
                before_right = right
                pair = [left, right]
                _advance(pair)
                self.assertEqual(pair[0], delay_value(amplitude, time+1))
                self.assertEqual(pair[1]-before_right, input_flux(amplitude, time-1))

    def test_family_endpoints_and_mass(self):
        work = {}
        family = capacity_family(work=work)
        self.assertEqual(work, dict(receiver_sweeps=9, receiver_gates=63))
        for cells in range(41):
            root = family.state(cells)
            source = list(root)
            phases = []
            for time in range(family.period):
                state = tuple(source)
                phases.append(state)
                self.assertEqual(state, family.state(cells, time))
                self.assertEqual(sum(state), family.mass(cells))
                self.assertEqual(state[-1], 0)
                _advance(source)
            self.assertEqual(tuple(source), root)
            self.assertEqual(len(set(phases)), 9)
            self.assertEqual(family.width(cells), 10+cells)
            self.assertEqual(family.mass(cells), 22+7*cells)

    def test_capacity_counterexample(self):
        family = capacity_family()
        root = family.state(3)
        self.assertEqual(root, (9, 0, 7, 8, 8, 1, 6, 1, 1, 1, 0, 1, 0))
        self.assertEqual(sum(root), 43)
        self.assertGreater(sum(root), len(root)**2//4)

    def test_large_coordinates_without_expansion(self):
        family = capacity_family()
        cells, time = 10**100+7, 10**150+11
        for position in (0, 1, 2, cells//2, cells+1, cells+2, cells+9):
            value = family.coordinate(cells, time, position)
            # Drop whole nine-cell periods in the middle to obtain a
            # small state with the same local temporal and spatial phase.
            if position < 2:
                small_position = position
            elif position < cells+2:
                small_position = 2+(position-2) % 9
            else:
                small_position = 2+(cells % 9+9)+(position-cells-2)
            small_cells = cells % 9+9
            source = list(family.state(small_cells))
            for _ in range(time % 9):
                _advance(source)
            self.assertEqual(value, source[small_position])
        self.assertEqual(family.terminal_visits(cells, time, 10**200), 0)

    def test_terminal_counts_for_a_nonsilent_receiver(self):
        # A single cell closes under the zero-net forcing. Its literal
        # terminal observations also check the two visits when d=1.
        for amplitude in range(1, 8):
            family = DelayFamily.compile(amplitude, (amplitude,))
            for cells in range(5):
                source = list(family.state(cells))
                observed = []
                for _ in range(4*family.period):
                    observed.append(int(source[-1] == 1))
                    _advance(source)
                for start in range(family.period):
                    for duration in range(2*family.period):
                        self.assertEqual(family.terminal_visits(cells, start, duration),
                                         sum(observed[start:start+duration]))

    def test_invalid_receivers_and_budget(self):
        for amplitude, root in ((0, (0,)), (True, (1,)), (7, ()),
                                (7, (True,)), (7, (6,)), (7, (7, 0, 0))):
            with self.assertRaises(ValueError):
                DelayFamily.compile(amplitude, root)
        work = {}
        with self.assertRaises(ReceiverBudgetExceeded):
            DelayFamily.compile(7, CAPACITY_RECEIVER, max_sweeps=8, work=work)
        self.assertEqual(work['receiver_sweeps'], 8)
        family = capacity_family()
        for cells, time in ((-1, 0), (1, True), (True, 0), (0, -1)):
            with self.assertRaises(ValueError):
                family.state(cells, time)


if __name__ == '__main__':
    unittest.main()
