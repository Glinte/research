"""Check observer recovery independently of the contact-lattice conjecture."""

import unittest

from completion_from_code import deletion_code
from contact_lattice import ContactLattice, contact_row
from contact_observer import (PeriodicContactCode, clock_profile, decode_events,
                              local_contact_rules, phantom_four,
                              realize_erodible_history)
from eroding_prefix import ErasureClassifier
from root_terminal_observation import primitive_word
from scalar_counter import _advance
from snaperz import states, sweep


def cycle(source):
    result = []
    current = source
    while not result or current != source:
        result.append(current)
        current = sweep(current)
    return result


class ContactObserverTests(unittest.TestCase):
    def test_every_balanced_marker_uses_the_shorter_contact(self):
        for n in range(1, 9):
            for source in states(n):
                after = list(source)
                _advance(after)
                mask = contact_row(after)
                for k in range(1, n + 1):
                    if not contact_row(source) & (1 << (k - 1)):
                        continue
                    prefix = list(source[:k])
                    _advance(prefix)
                    if prefix[-1]:
                        prefix.pop()
                    predicted = k - (1 if k == 1 else (mask >> (k - 2)) & 1)
                    self.assertEqual(len(prefix), predicted)
                    self.assertEqual(prefix, after[:predicted])

    def test_all_small_codes_clocks_and_reconstructions(self):
        classifier = ErasureClassifier()
        for n in range(1, 10):
            seen = set()
            for source in states(n):
                if source in seen:
                    continue
                orbit = cycle(source)
                seen.update(orbit)
                rows = tuple(map(contact_row, orbit))
                self.assertTrue(local_contact_rules(n, rows))
                profile = clock_profile(n, rows)
                erodible = classifier.classify(source)[0] == 0
                if not erodible:
                    self.assertEqual(profile['status'], 'missing_contact')
                    self.assertEqual(realize_erodible_history(n, rows)['status'],
                                     'no_erodible_realization')
                    continue
                self.assertEqual(len(primitive_word(rows)), len(orbit))
                table = PeriodicContactCode(n, rows)
                for phase, x in enumerate(orbit):
                    reference = deletion_code(x, 10000)
                    self.assertEqual(reference['status'], 'complete')
                    code = table.code(phase)
                    self.assertEqual(tuple(code['events']), reference['events'])
                    self.assertEqual(profile['clocks'][phase], code['clock'])
                    self.assertEqual(decode_events(code['events'])['state'], x)
                realized = realize_erodible_history(n, rows + rows)
                self.assertEqual(realized['status'], 'realized')
                self.assertEqual(realized['state'], source)
                self.assertEqual(realized['period'], len(orbit))
                self.assertEqual(realized['terminal_visits'],
                                 sum(x[-1] for x in orbit))

    def test_finite_horizon_distinguishes_every_other_state(self):
        classifier = ErasureClassifier()
        for n in range(1, 7):
            domain = list(states(n))
            for x in domain:
                core, H = classifier.classify(x)
                if core:
                    continue
                for y in domain:
                    if x == y:
                        continue
                    a, b = x, y
                    distinguished = False
                    for _ in range(H - 1):
                        a, b = sweep(a), sweep(b)
                        if contact_row(a) != contact_row(b):
                            distinguished = True
                            break
                    self.assertTrue(distinguished, (x, y, H))

    def test_terminal_aliases_are_separated(self):
        first = (3, 0, 0, 3, 0, 0, 1, 2, 0, 2, 0, 1)
        second = (2, 0, 2, 2, 0, 0, 1, 2, 0, 2, 0, 1)
        a, b = cycle(first), cycle(second)
        self.assertEqual([x[-1] for x in a], [x[-1] for x in b])
        self.assertNotEqual(list(map(contact_row, a)), list(map(contact_row, b)))
        hidden = cycle((1, 1, 2, 1, 1, 0, 1, 2, 1, 1, 1, 0))
        self.assertEqual(len(hidden), 146)
        self.assertEqual(len(primitive_word([x[-1] for x in hidden])), 73)
        rows = tuple(map(contact_row, hidden))
        answer = realize_erodible_history(12, rows)
        self.assertEqual(answer['period'], 146)
        self.assertEqual(answer['code']['clock'], 20)

    def test_phantoms_pass_local_rules_and_fail_realizability(self):
        for r in range(11):
            width, rows = phantom_four(r)
            self.assertTrue(local_contact_rules(width, rows))
            lattice = ContactLattice(width)
            for row in rows:
                lattice.add(row)
            self.assertEqual(lattice.rank, 4)
            result = realize_erodible_history(width, rows)
            self.assertEqual(result['status'], 'no_erodible_realization')
        width, rows = phantom_four(0)
        table = PeriodicContactCode(width, rows)
        decoded = [decode_events(table.code(t)['events']) for t in range(4)]
        self.assertTrue(all(x['status'] == 'complete' for x in decoded))
        self.assertNotEqual(sweep(decoded[-1]['state']), decoded[0]['state'])
        columns = (63, 40, 39, 34, 30, 53, 63)
        rows = tuple(sum(((column >> t) & 1) << k
                         for k, column in enumerate(columns[1:])) for t in range(6))
        self.assertTrue(local_contact_rules(6, rows))
        lattice = ContactLattice(6)
        for row in rows:
            lattice.add(row)
        self.assertEqual(lattice.index, 2)
        result = realize_erodible_history(6, rows)
        self.assertEqual(result['reason'], 'invalid_code')
        self.assertEqual(result['decoding']['invalid_time'], 7)
        self.assertEqual(result['decoding']['partial_state'], (1, 1))

    def test_caps_and_input_validation(self):
        rows = tuple(map(contact_row, cycle((3, 0, 0))))
        self.assertEqual(realize_erodible_history(3, rows, 0)['status'],
                         'inverse_sweep_cap')
        self.assertEqual(realize_erodible_history(3, rows, 100, 0)['status'],
                         'forward_sweep_cap')
        for width, bad in ((0, (1,)), (2, (1,)), (2, (4,)), (1, (True,)), (1, ())):
            with self.assertRaises(ValueError):
                PeriodicContactCode(width, bad)
        for events in ((), (0,), (1, 1), (2, 1), (True,)):
            with self.assertRaises(ValueError):
                decode_events(events)
        with self.assertRaises(ValueError):
            realize_erodible_history(3, rows, -1)
        with self.assertRaises(ValueError):
            phantom_four(-1)


if __name__ == '__main__':
    unittest.main()
