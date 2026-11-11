import unittest

from eroding_prefix import ErasureClassifier
from queue_arrival_obstruction import queue_run, second_tick_root_certificate
from snaperz import sweep


class QueueArrivalTests(unittest.TestCase):
    def test_finite_horizon_decreases_under_extra_input(self):
        self.assertEqual(queue_run((1,), limit=1)['departure_count'], 1)
        result = queue_run((1,), (1,), limit=1)
        self.assertEqual(result['departure_count'], 0)
        self.assertEqual(result['remaining_state'], [2, 0])
        self.assertEqual(result['status'], 'work_limit')

    def test_eventual_decrease_has_an_exact_silent_cycle(self):
        initial = (2, 1, 0)
        no_input = queue_run(initial)
        extra_input = queue_run(initial, (1,), detect_cycle=True)
        self.assertEqual(no_input['departures'], [1, 3, 4])
        self.assertEqual(extra_input['status'], 'silent_cycle')
        self.assertEqual(extra_input['cycle_length'], 3)
        self.assertEqual(extra_input['departure_count'], 0)

    def test_whole_core_certificates_against_independent_classifier(self):
        classifier = ErasureClassifier()
        for width in range(3, 17):
            certificate = second_tick_root_certificate(width)
            state = certificate['post_injection_state']
            self.assertEqual(state, (1,)+sweep((width,)+(0,)*(width-1)))
            self.assertEqual(classifier.classify(state)[0], width+1)
        for width in (32, 64, 128, 1000):
            self.assertEqual(second_tick_root_certificate(width)['balanced_prefix_lengths'],
                             [1, width+1])

    def test_two_terminating_arrivals_reverse_completion_order(self):
        for width in range(2, 23):
            initial = (width,)+(0,)*(width-1)
            early = queue_run(initial, (1,))
            late = queue_run(initial, (width,))
            ones = queue_run((1,)*width)
            self.assertEqual(early['status'], 'complete')
            self.assertEqual(late['status'], 'complete')
            self.assertEqual(early['elapsed_ticks'], width+1+ones['elapsed_ticks'])
            self.assertEqual(late['elapsed_ticks'], width-1+ones['elapsed_ticks'])
            self.assertEqual(early['departure_count'], width+1)
            self.assertEqual(late['departure_count'], width+1)
        for arrival, expected in ((1, 7), (3, 5)):
            self.assertEqual(queue_run((3, 0, 0), (arrival,))['elapsed_ticks'], expected)

    def test_caps_and_validation(self):
        self.assertEqual(queue_run((2, 1, 0), (1,), limit=2)['status'], 'work_limit')
        self.assertEqual(queue_run((1,), limit=0)['elapsed_ticks'], 0)
        for arrivals in ((0,), (2, 1), (1, 1)):
            with self.assertRaises(ValueError):
                queue_run((1,), arrivals)


if __name__ == '__main__':
    unittest.main()
