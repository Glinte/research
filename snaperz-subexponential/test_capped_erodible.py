from collections import Counter
from dataclasses import replace
import unittest

from bounded_four_wave import wave_state
from bounded_three import TAIL_CYCLES
from capped_erodible import (advance_capped_erodible, extend_prefixes,
                            terminal_cycles)
from capped_erodible_audit import erases, verify_prefix
from capped_erodible_catalogue import CYCLES
from scalar_counter import _advance
from snaperz import states


class CappedErodibleTests(unittest.TestCase):
    def test_cap_three_certificate_recovers_known_complete_tails(self):
        previous, found = {()}, {}
        for width in range(1, 7):
            certificate = extend_prefixes(previous, 3)
            verify_prefix(certificate, previous, Counter())
            previous = certificate.retained
            found[width] = {x for orbit in terminal_cycles(previous) for x in orbit}
        self.assertFalse(previous)
        for width in range(1, 6):
            self.assertEqual(found[width], set(TAIL_CYCLES[width]))
        self.assertEqual(found[6], set())

    def test_missing_edges_vertices_contacts_and_bad_components_are_rejected(self):
        certificate = extend_prefixes({()}, 4)
        verify_prefix(certificate, {()}, Counter())
        bad_rows = list(certificate.rows)
        bad_rows[0] = ()
        for broken in (
                replace(certificate, rows=tuple(bad_rows)),
                replace(certificate, vertices=certificate.vertices[:-1]),
                replace(certificate, retained=frozenset()),
                replace(certificate, components=tuple((i,) for i in range(4))),
                replace(certificate, components=((0, 1, 2),))):
            with self.assertRaises(AssertionError):
                verify_prefix(broken, {()}, Counter())

    def test_all_small_states_against_full_orbits_and_actual_erasure(self):
        for width in range(1, 9):
            seen = set()
            for root in states(width):
                if root in seen:
                    continue
                orbit, state = [], list(root)
                while tuple(state) not in seen:
                    seen.add(tuple(state))
                    orbit.append(tuple(state))
                    _advance(state)
                expected = all(max(x) <= 4 for x in orbit) and erases(root, Counter())
                for x in orbit:
                    self.assertEqual(advance_capped_erodible(x, 0) is not None, expected)

    def test_complete_catalogue_and_long_queries(self):
        self.assertEqual(len(CYCLES), 28)
        self.assertEqual(sum(p for _, p, _, _ in CYCLES), 715)
        for width, period, root, visits in CYCLES:
            state, orbit = list(root), []
            for _ in range(period):
                orbit.append(tuple(state))
                self.assertLessEqual(max(state), 4)
                _advance(state)
            self.assertEqual(tuple(state), root)
            self.assertEqual(sum(x[-1] for x in orbit), visits)
            self.assertTrue(erases(root, Counter()))
            for phase, x in enumerate(orbit):
                duration = 10**100+phase
                result = advance_capped_erodible(x, duration)
                laps, remainder = divmod(duration, period)
                expected = laps*visits+sum(orbit[(phase+t) % period][-1] for t in range(remainder))
                self.assertEqual(result['endpoint'], orbit[(phase+duration) % period])
                self.assertEqual(result['terminal_visits'], expected)
                following = advance_capped_erodible(x, duration+1)
                endpoint = list(result['endpoint'])
                _advance(endpoint)
                self.assertEqual(following['endpoint'], tuple(endpoint))
                self.assertEqual(following['terminal_visits'], expected+result['endpoint'][-1])
        self.assertEqual(advance_capped_erodible((), 10**100)['terminal_visits'], 0)

    def test_persistent_cap_erodibility_and_width_are_substantive(self):
        self.assertIsNone(advance_capped_erodible(wave_state(20), 1))
        self.assertIsNone(advance_capped_erodible((1,)*21, 1))
        # This erasure path stays capped and empties, but its closed orbit escapes.
        x = (1,1,2,0,1,2,0,1,1,1,2,1,1,0)
        state = list(x)
        while state:
            self.assertLessEqual(max(state), 4)
            _advance(state)
            if state[-1] == 1:
                state.pop()
        self.assertIsNone(advance_capped_erodible(x, 1))

    def test_invalid_inputs_and_inconclusive_budgets(self):
        for state in ((0, 2), (2,), (-1,), (True,)):
            with self.assertRaises(ValueError):
                advance_capped_erodible(state, 1)
        for duration in (-1, True, 0.5):
            with self.assertRaises(ValueError):
                advance_capped_erodible((1,), duration)
        with self.assertRaises(RuntimeError):
            extend_prefixes({()}, 4, max_vertices=1)
        for cap in (0, True, 0.5):
            with self.assertRaises(ValueError):
                extend_prefixes({()}, cap)
        with self.assertRaises(ValueError):
            extend_prefixes(set(), 4)


if __name__ == '__main__':
    unittest.main()
