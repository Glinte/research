import unittest

from arithmetic_return_family import inverse_sweep
from canonical_loop_markers import balanced_lengths, count_tail_first, cycle_marker_maps, root_tail_match
from eroding_prefix import ErasureClassifier
from scalar_counter import _advance
from snaperz import states


def cycle(source):
    result, current = [], list(source)
    while True:
        result.append(tuple(current))
        _advance(current)
        if tuple(current) == source:
            return result


def literal_marker(source, duration):
    current = list(source)
    for _ in range(duration):
        if not current:
            break
        _advance(current)
        if current[-1] == 1:
            current.pop()
    return tuple(current)


class CanonicalLoopMarkersTests(unittest.TestCase):
    def test_composed_maps_against_separate_eroders(self):
        for n in range(1, 8):
            seen = set()
            for source in states(n):
                if source in seen:
                    continue
                orbit = cycle(source)
                seen.update(orbit)
                prime = any(len(balanced_lengths(x)) == 2 for x in orbit)
                for phase, labels, image in cycle_marker_maps(orbit):
                    state = orbit[phase]
                    for k, remaining in zip(labels, image):
                        residual = literal_marker(state[:k], len(orbit))
                        self.assertEqual(residual, state[:remaining])
                    if prime:
                        self.assertTrue(all(k == 0 for k in image[:-1]))

    def test_canonical_tail_and_all_phase_excesses(self):
        classifier = ErasureClassifier()
        for n in range(2, 26):
            root = (n,) + (0,) * (n - 1)
            orbit = cycle(root)
            p = len(orbit)
            s = p - n + 1
            self.assertEqual(max(t for t, x in enumerate(orbit) if x[-1]), s)
            h = classifier.classify(root)[1]
            e = max(0, h - s)
            excess = []
            for t, x in enumerate(orbit):
                H = classifier.classify(x)[1]
                if t < s:
                    self.assertLessEqual(H, p - t)
                else:
                    self.assertEqual(H, p - t + h)
                self.assertEqual(H > p, s <= t < h)
                excess.append(max(0, H - p))
            self.assertEqual(sum(excess), e * (e + 1) // 2)
            self.assertEqual(sum(value > 0 for value in excess), e)
            for t, labels, image in cycle_marker_maps(orbit):
                expected = () if t < s else literal_marker(root, t)
                self.assertEqual(orbit[t][:image[-1]], expected)
                self.assertTrue(all(k == 0 for k in image[:-1]))

    def test_inverse_tail_formula_and_all_match_offsets(self):
        for n in range(1, 31):
            root = current = (n,) + (0,) * (n - 1)
            universal = ()
            for j in range(n):
                self.assertEqual(current, universal + (n - j,) + (0,) * (n - j - 1))
                match = root_tail_match(n, current)
                self.assertEqual(match['backward_steps'], j)
                self.assertEqual(match['work']['inverse_sweeps'], j)
                if j < n - 1:
                    before = current
                    current = inverse_sweep(current)
                    check = list(current)
                    _advance(check)
                    self.assertEqual(tuple(check), before)
                    universal = inverse_sweep(universal + (1,))
            self.assertEqual(current[-1], 1)
        self.assertEqual(root_tail_match(4, (1, 1, 2, 0))['status'], 'not_in_root_tail')

    def test_complete_counter_both_branches(self):
        branches = set()
        for n in range(1, 31):
            result = count_tail_first(n)
            orbit = cycle((n,) + (0,) * (n - 1))
            p, v = len(orbit), sum(x[-1] for x in orbit)
            self.assertEqual(result['status'], 'complete')
            self.assertEqual((result['period'], result['terminal_visits']), (p, v))
            h = result['seed']['clock']
            single = p - h <= n - 1
            self.assertEqual(result['branch'] == 'single_completion', single)
            self.assertEqual(result['work']['erasure_sweeps'], h if single else h + p)
            if single:
                self.assertEqual(result['work']['completion_queries'], 1)
            branches.add(result['branch'])
        self.assertEqual(branches, {'single_completion', 'completion_cycle'})
        self.assertEqual(count_tail_first(1)['pulses'], 1)
        self.assertEqual(count_tail_first(1)['epsilon'], 0)

    def test_caps_and_validation(self):
        for options in ({'erasure_sweep_cap': 0}, {'assembly_sweep_cap': 0},
                        {'erasure_sweep_cap': 16}):
            result = count_tail_first(8, **options)
            self.assertNotEqual(result['status'], 'complete')
            self.assertNotIn('period', result)
        with self.assertRaises(ValueError):
            root_tail_match(4, (1, 1))
        with self.assertRaises(ValueError):
            count_tail_first(0)
        with self.assertRaises(ValueError):
            count_tail_first(4, retain_jumps=1)
        with self.assertRaises(ValueError):
            list(cycle_marker_maps([]))


if __name__ == '__main__':
    unittest.main()
