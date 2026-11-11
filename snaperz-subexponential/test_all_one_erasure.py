import unittest
from dataclasses import replace

from all_one_erasure import LetterLimit, discover, verify
from eroding_prefix import erase_step


class AllOneErasureTests(unittest.TestCase):
    def test_general_fixed_time_endpoints(self):
        certificates = [discover(t, 128) for t in range(26)]
        for certificate in certificates:
            verify(certificate)
            self.assertLessEqual(certificate.work.binary_transitions,
                                 2 * certificate.work.layer_dispatches)
        for n in range(65):
            state = (1,) * n
            for certificate in certificates:
                self.assertEqual(certificate.endpoint(n).state(), state,
                                 (n, certificate.time))
                state = erase_step(state)

    def test_no_finite_terminal_flush(self):
        certificate = discover(1, 2)
        self.assertEqual(certificate.emissions[0], '1')
        self.assertEqual(certificate.endpoint(1).state(), ())
        self.assertEqual(certificate.endpoint(2).state(), (2, 0))
        self.assertIsNone(discover(2, 4).rounding_rule())

    def test_uniform_rounding_rules(self):
        first = discover(23, 16)
        second = discover(475, 64)
        self.assertEqual((first.preperiod, first.period), (0, 16))
        self.assertEqual((second.preperiod, second.period), (32, 32))
        verify(first)
        verify(second)
        rules = {23: first.rounding_rule(), 475: second.rounding_rule()}
        self.assertEqual(rules[23].plateau_start, 16)
        self.assertEqual(rules[475].plateau_start, 32)
        self.assertEqual(len(rules[475].prefix), 24)
        self.assertEqual(len(rules[475].block), 32)
        for n in range(161):
            state = (1,) * n
            for t in range(1, 476):
                state = erase_step(state)
                if t in rules:
                    certificate = first if t == 23 else second
                    self.assertEqual(certificate.endpoint(n).state(), state)
                    if n >= rules[t].start:
                        self.assertEqual(rules[t].endpoint(n).materialize(), state)

    def test_time_plateaus_preserve_nonempty_endpoints(self):
        rule = discover(475, 64).rounding_rule()
        state = rule.prefix
        elapsed = 0
        while state and elapsed < 2000:
            state = erase_step(state)
            elapsed += 1
        self.assertFalse(state)
        self.assertEqual(elapsed, 1848)
        self.assertEqual(rule.time + elapsed, 2323)
        for n in range(32, 64):
            self.assertEqual(rule.endpoint(n).materialize(), rule.prefix)

    def test_huge_width_is_not_materialized(self):
        certificate = discover(475, 64)
        rule = certificate.rounding_rule()
        n = 10**100 + 17
        endpoint = rule.endpoint(n)
        self.assertEqual(endpoint.copies, n // 32 - 1)
        self.assertEqual(n - endpoint.width, 25)
        self.assertEqual(certificate.endpoint(n).width, endpoint.width)
        self.assertEqual(certificate.endpoint(n).bit_length, 2 * endpoint.width)
        self.assertEqual(endpoint.at(0), 2)
        self.assertEqual(endpoint.at(24), 10)
        self.assertEqual(endpoint.at(endpoint.width - 1), 0)
        with self.assertRaises(ValueError):
            endpoint.materialize(1000)
        with self.assertRaises(ValueError):
            certificate.endpoint(n).materialize(2000)
        with self.assertRaises(IndexError):
            endpoint.at(endpoint.width)

    def test_tampered_certificates_are_rejected(self):
        certificate = discover(23, 16)
        bad_emissions = ('0',) + certificate.emissions[1:]
        mutations = [replace(certificate, emissions=bad_emissions),
                     replace(certificate, loop_configuration=('S',) * 23),
                     replace(certificate, preperiod=1, period=15),
                     replace(certificate, period=0)]
        for candidate in mutations:
            with self.assertRaises(ValueError):
                verify(candidate)

    def test_caps_and_invalid_inputs(self):
        with self.assertRaises(LetterLimit) as caught:
            discover(475, 63)
        self.assertEqual(caught.exception.work.letters, 63)
        self.assertEqual(caught.exception.work.stored_configurations, 64)
        with self.assertRaises(LetterLimit):
            discover(0, 0)
        for args in [(-1, 2), (True, 2), (1, -1), (1, 1.5)]:
            with self.assertRaises(ValueError):
                discover(*args)
        rule = discover(475, 64).rounding_rule()
        with self.assertRaises(ValueError):
            rule.endpoint(31)
        with self.assertRaises(ValueError):
            rule.endpoint(True)


if __name__ == '__main__':
    unittest.main()
