import unittest

from snaperz import states, sweep
from template_synthesis import prefix_color
from wave_arrival import WavePhase, drive_wave, packet_arrival_pairs, absorb_prefix
from wave_suffix_return import PacketState, LiteralTailPowers


class WaveArrivalTests(unittest.TestCase):
    def test_all_phases_single_arrival(self):
        for width in range(5, 80):
            initial = WavePhase(width)
            for phase in range(initial.period):
                current = WavePhase(width, phase)
                source = (1,)+current.materialize()
                result = current.arrival()
                if result is None:
                    self.assertEqual(prefix_color(source[:3]), 0)
                    self.assertEqual(prefix_color(sweep(source)[:3]), 0)
                else:
                    self.assertEqual(prefix_color(source[:3]), 1)
                    self.assertEqual(result.materialize(), sweep(source))
                    self.assertEqual(result.materialize()[-1], 0)

    def test_compressed_alternating_arrivals(self):
        for width in range(5, 20):
            for phase in range(3*width-8):
                initial = WavePhase(width, phase)
                for count in (0, 1, 2, 7):
                    result = initial.paired_arrivals(count)
                    if result is None:
                        self.assertIsNone(initial.arrival())
                        continue
                    source = initial.materialize()
                    for _ in range(count):
                        source = sweep(sweep((1,)+source))
                    self.assertEqual(result.materialize(), source)
        huge = 10**100+7
        self.assertEqual(WavePhase(9).paired_arrivals(huge), WavePhase(9+huge))
        self.assertEqual(WavePhase(9, 4).paired_arrivals(huge),
                         WavePhase(9+huge, 4+3*huge))

    def test_explicit_input_and_first_escape(self):
        for width in range(5, 13):
            for phase in range(3*width-8):
                for arrivals in ((), (1,), (1, 3, 5, 7), (2, 3, 9), (20, 40)):
                    initial = WavePhase(width, phase)
                    result = drive_wave(initial, arrivals, 45)
                    source = initial.materialize()
                    for tick in range(1, result['elapsed']+1):
                        source = sweep(((1,) if tick in arrivals else ())+source)
                        self.assertEqual(source[-1], 0)
                    self.assertEqual(source, result['endpoint'].materialize())
                    if result['status'] == 'phase_escape':
                        self.assertEqual(result['first_unsupported_arrival'], result['elapsed']+1)
                        self.assertEqual(prefix_color(((1,)+source)[:3]), 0)

    def test_general_packet_pairs(self):
        for m in range(1, 7):
            for controller in states(m+1):
                if controller[0] < 2:
                    continue
                for k in (4, m+5):
                    initial = PacketState(k, controller[0]-1, controller[1:])
                    for count in (0, 1, 3):
                        result = packet_arrival_pairs(initial, count)
                        source, visits = initial.materialize(), 0
                        for _ in range(count):
                            source = (1,)+source
                            for _ in range(2):
                                visits += source[-1]
                                source = sweep(source)
                        self.assertEqual(source, result['endpoint'].materialize())
                        self.assertEqual(visits, result['terminal_visits'])
                        self.assertEqual(visits % 2, result['terminal_parity'])

    def test_large_packet_control(self):
        # No k>=h+2 promise is needed for arrival pairs.
        initial = PacketState(4, 6, (0,)*6)
        powers = LiteralTailPowers(1)
        count = 10**100+7
        result = packet_arrival_pairs(initial, count, powers)
        self.assertEqual(result['endpoint'], PacketState(4+count, 6, (0,)*6))
        self.assertEqual(result['elapsed'], 2*count)
        self.assertEqual(result['terminal_visits'], 0)
        self.assertEqual(powers.work['sweeps'], 1)

    def test_moving_cut_and_canonical_controls(self):
        for n, time, cut, width, elapsed, arrivals in (
                (29, 2847, 23, 5, 11, 2), (33, 8945, 26, 6, 23, 2)):
            source = (n,)+(0,)*(n-1)
            for _ in range(time):
                source = sweep(source)
            wave = WavePhase(width)
            self.assertEqual(source[cut:cut+width], wave.materialize())
            result = absorb_prefix(source[:cut], wave, source[cut+width:])
            self.assertEqual(result['elapsed'], elapsed)
            self.assertEqual(result['accepted_arrivals'], arrivals)
            self.assertEqual(result['status'], 'phase_escape')
            visits = 0
            for _ in range(elapsed):
                visits += source[-1]
                source = sweep(source)
            self.assertEqual(result['prefix']+result['wave'].materialize()+result['tail'], source)
            self.assertEqual(result['terminal_visits'], visits)
            self.assertEqual(result['prefix_sweeps'], elapsed+1)
        absorbed = absorb_prefix((1,), WavePhase(5))
        self.assertEqual(absorbed['status'], 'prefix_absorbed')
        self.assertEqual(absorbed['prefix'], ())
        limited = absorb_prefix((2, 0), WavePhase(5), max_prefix_sweeps=0)
        self.assertEqual(limited['status'], 'sweep_budget')
        self.assertEqual(limited['elapsed'], 0)

    def test_even_sector_packet_exclusion(self):
        def compatible(word):
            def good(a, b):
                return (a == 0 and b % 2 == 0) or (a % 2 == b % 2 == 1)
            return any(all(good(word[j], word[j+1])
                           for j in range(offset, len(word)-1, 2))
                       for offset in (0, 1))
        for width in range(5, 50):
            for phase in range(3*width-8):
                self.assertEqual(compatible(WavePhase(width, phase).materialize()),
                                 width == 5 and phase in (3, 5))
        for m in range(1, 6):
            k = max(5, m+2)
            for controller in states(m+1):
                if controller[0] < 2:
                    continue
                initial = PacketState(k, controller[0]-1, controller[1:])
                source = initial.materialize()
                for _ in range(3*k+initial.packet-6):
                    self.assertFalse(compatible(source[:5]), (initial, source))
                    source = sweep(source)

    def test_validation(self):
        for width in (4, True, 5.5):
            with self.assertRaises(ValueError):
                WavePhase(width)
        for arrivals, horizon in (((1, 1), 4), ((0,), 4), ((5,), 4), ((), -1)):
            with self.assertRaises(ValueError):
                drive_wave(WavePhase(5), arrivals, horizon)
        for count in (-1, True, 1.5):
            with self.assertRaises(ValueError):
                WavePhase(5).paired_arrivals(count)
            with self.assertRaises(ValueError):
                packet_arrival_pairs(PacketState(4, 1, (0,)), count)


if __name__ == '__main__':
    unittest.main()
