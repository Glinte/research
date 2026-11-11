import unittest

from canonical_packet_guard import packet_suffixes, guarded_return
from local_score_obstruction import sector
from snaperz import states, sweep
from wave_suffix_return import PacketState, LiteralTailPowers


def canonical_phase(n, time):
    x = (n,)+(0,)*(n-1)
    for _ in range(time):
        x = sweep(x)
    return x


class CanonicalPacketGuardTests(unittest.TestCase):
    def test_sector_local_exclusion(self):
        for n in range(2, 11, 2):
            for x in states(n):
                if sector(x) in (0, 1):
                    self.assertFalse(any(x[j] > 0 and x[j] % 2 == 0 and x[j-1] > 0
                                         for j in range(1, n)), x)
                    self.assertEqual(list(packet_suffixes(x)), [])

    def test_recognizer_against_all_balanced_cuts(self):
        for n, time in ((15, 84), (29, 2847), (33, 3933), (35, 5944)):
            x = canonical_phase(n, time)
            expected = []
            for cut in range(1, n):
                if sum(x[:cut]) != cut:
                    continue
                for k in range(4, n-cut):
                    m, h = n-cut-k, x[cut]-2
                    if k < m+2 or not 1 <= h <= m:
                        continue
                    try:
                        packet = PacketState(k, h, x[cut+k:])
                    except ValueError:
                        continue
                    if packet.materialize() == x[cut:]:
                        expected.append((cut, packet))
            self.assertEqual(list(packet_suffixes(x)), expected)
            self.assertTrue(expected)

    def test_guarded_return_against_literal_products(self):
        successes = failures = 0
        for left_width in range(1, 7):
            for prefix in states(left_width):
                for m in range(1, 4):
                    k = max(4, m+2)
                    for controller in states(m+1):
                        if controller[0] < 2:
                            continue
                        packet = PacketState(k, controller[0]-1, controller[1:])
                        self.check_block(prefix, packet)
                        result = guarded_return(prefix, packet)
                        successes += result['status'] == 'complete'
                        failures += result['status'] == 'incoming_interaction'
        self.assertGreater(successes, 0)
        self.assertGreater(failures, 0)

    def check_block(self, prefix, packet):
        powers = LiteralTailPowers()
        result = guarded_return(prefix, packet, powers)
        x, left, right = prefix+packet.materialize(), prefix, packet.materialize()
        visits = 0
        steps = result['elapsed'] or result['first_interaction']
        for t in range(1, steps+1):
            visits += x[-1]
            x, left, right = sweep(x), sweep(left), sweep(right)
            if result['status'] == 'complete' or t < steps:
                self.assertEqual(x, left+right)
            else:
                self.assertNotEqual(x, left+right)
        if result['status'] == 'complete':
            self.assertEqual(result['endpoint'], x)
            self.assertEqual(result['terminal_visits'], visits)
            self.assertEqual(result['terminal_parity'], visits % 2)
        else:
            self.assertEqual(powers.work['sweeps'], 0)
            self.assertIsNone(result['endpoint'])
        self.assertEqual(result['prefix_sweeps'], steps)
        self.assertEqual(result['prefix_gates'], (len(prefix)-1)*steps)
        return result

    def test_canonical_controls(self):
        for n, time, cut, k, expected in ((15, 84, 10, 4, 'incoming_interaction'),
                                        (29, 2847, 23, 4, 'complete'),
                                        (35, 5944, 25, 7, 'complete')):
            x = canonical_phase(n, time)
            packet = PacketState(k, x[cut]-2, x[cut+k:])
            result = self.check_block(x[:cut], packet)
            self.assertEqual(result['status'], expected)

    def test_contact_at_endpoint_is_not_safe(self):
        packet = PacketState(4, 1, (0,))  # Duration seven.
        result = guarded_return((8,)+(0,)*7, packet)
        self.assertEqual(result['status'], 'incoming_interaction')
        self.assertEqual(result['first_interaction'], 7)
        result = self.check_block((9,)+(0,)*8, packet)
        self.assertEqual(result['status'], 'complete')

    def test_validation(self):
        packet = PacketState(4, 1, (0,))
        for prefix in ((), (0, 2), (1, 0)):
            with self.assertRaises(ValueError):
                guarded_return(prefix, packet)
        with self.assertRaises(ValueError):
            guarded_return((1,), PacketState(4, 3, (0, 0, 0)))
        with self.assertRaises(ValueError):
            list(packet_suffixes((0, 2)))


if __name__ == '__main__':
    unittest.main()
