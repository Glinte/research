"""Charge cycle discovery, monodromy analysis, and the tail-first counter."""

from collections import Counter, defaultdict
from hashlib import sha256
import json
from pathlib import Path

from canonical_loop_markers import balanced_lengths, count_tail_first, cycle_marker_maps
from eroding_prefix import ErasureClassifier
from scalar_counter import _advance
from snaperz import states


class Reference:
    def __init__(self):
        self.work = Counter()

    def advance(self, state, kind):
        self.work[kind + '_sweeps'] += 1
        self.work[kind + '_gates'] += max(0, len(state) - 1)
        _advance(state)

    def cycle(self, source):
        current, result = list(source), []
        for _ in range(2_000_000):
            result.append(tuple(current))
            self.advance(current, 'ordinary')
            if tuple(current) == source:
                return result
        raise AssertionError('independent cycle reference cap exhausted')

    def erode(self, source, duration=None):
        current, elapsed = list(source), 0
        limit = 2_000_000 if duration is None else duration
        while current and elapsed < limit:
            self.advance(current, 'erasure')
            elapsed += 1
            if current[-1] == 1:
                current.pop()
        if current and duration is None:
            raise AssertionError('independent erasure reference cap exhausted')
        return tuple(current), elapsed


def abstract_maps(b):
    def visit(prefix):
        if len(prefix) == b + 1:
            yield prefix
            return
        for value in range(prefix[-1], len(prefix) + 1):
            yield from visit(prefix + (value,))
    yield from visit((0,))


def audit():
    here = Path(__file__).resolve().parent
    reference = Reference()
    map_work = {}
    observed = defaultdict(dict)
    rows = []
    for width in range(1, 13):
        seen = set()
        cycles = prime_cycles = prime_states = 0
        prime_erodible = prime_silent = checked_markers = 0
        maximum_stabilization = 0
        for source in states(width):
            if source in seen:
                continue
            orbit = reference.cycle(source)
            seen.update(orbit)
            cycles += 1
            prime = any(len(balanced_lengths(x)) == 2 for x in orbit)
            silent = all(x[-1] == 0 for x in orbit)
            if prime:
                prime_cycles += 1
                prime_states += len(orbit)
                prime_silent += silent
                prime_erodible += not silent
            for phase, labels, image in cycle_marker_maps(orbit, map_work):
                index = {k: i for i, k in enumerate(labels)}
                ranked = tuple(index[k] for k in image)
                assert list(ranked) == sorted(ranked)
                assert all(value <= k for k, value in enumerate(ranked))
                b = len(labels) - 1
                observed[b].setdefault(ranked, {
                    'source': orbit[phase], 'period': len(orbit),
                    'balanced_lengths': labels, 'image': image})
                for start in range(b + 1):
                    current, depth = start, 0
                    while ranked[current] != current:
                        current = ranked[current]
                        depth += 1
                    maximum_stabilization = max(maximum_stabilization, depth)
                if prime:
                    assert all(k == 0 for k in image[:-1])
                    assert (image[-1] == width) == silent
                if width <= 8:
                    for k, remaining in zip(labels, image):
                        residual, _ = reference.erode(orbit[phase][:k], len(orbit))
                        assert residual == orbit[phase][:remaining]
                        checked_markers += 1
        rows.append({'width': width, 'states': len(seen), 'cycles': cycles,
                     'prime_cycles': prime_cycles, 'prime_cycle_states': prime_states,
                     'prime_erodible_cycles': prime_erodible,
                     'prime_silent_cycles': prime_silent,
                     'independent_prefix_checks': checked_markers,
                     'maximum_map_stabilization': maximum_stabilization})
    for b in (1, 2, 3):
        assert set(observed[b]) == set(abstract_maps(b))
    print('Complete-domain loop maps and prime collapse verified', flush=True)

    classifier = ErasureClassifier()
    canonical_phases = []
    for width in range(2, 31):
        root = (width,) + (0,) * (width - 1)
        orbit = reference.cycle(root)
        period, h = len(orbit), classifier.classify(root)[1]
        s = period - width + 1
        assert max(t for t, x in enumerate(orbit) if x[-1]) == s
        excesses, over = [], []
        for phase, state in enumerate(orbit):
            H = classifier.classify(state)[1]
            assert (H <= period - phase if phase < s else H == period - phase + h)
            assert (H > period) == (s <= phase < h)
            if H > period:
                over.append({'phase': phase, 'clock': H, 'excess': H - period})
                excesses.append(H - period)
        e = max(0, h - s)
        assert len(over) == e and sum(excesses) == e * (e + 1) // 2
        # Build the root eraser once, rather than once per marker query.
        residual, root_lengths = list(root), []
        for phase in range(period):
            root_lengths.append(len(residual))
            if residual:
                reference.advance(residual, 'erasure')
                if residual[-1] == 1:
                    residual.pop()
        for phase, labels, image in cycle_marker_maps(orbit, map_work):
            assert all(k == 0 for k in image[:-1])
            assert image[-1] == (0 if phase < s else root_lengths[phase])
        canonical_phases.append({'width': width, 'period': period, 'root_clock': h,
                                 'last_terminal_phase': s, 'nonzero_loop_maps': e,
                                 'excess_sum': sum(excesses), 'exceptions': over})
    print('All canonical phases through width 30 verified', flush=True)

    fixture_paths = ['results/completion-from-deletion-code.json',
                     'results/erasure-completion-counter.json']
    saved = [json.loads((here / name).read_text()) for name in fixture_paths]
    baseline = {row['width']: row for row in saved[0]['canonical_controls']}
    completion_baseline = {row['width']: row for row in saved[1]['canonical_controls']}
    controls, counter_work = [], Counter()
    large_samples = []
    for width in [*range(1, 41), 50, 69]:
        result = count_tail_first(width)
        assert result['status'] == 'complete'
        for key in ('period', 'terminal_visits', 'epsilon', 'pulses'):
            assert result[key] == baseline[width][key]
        period, h = result['period'], result['seed']['clock']
        assert (result['branch'] == 'single_completion') == (period - h <= width - 1)
        assert (result['branch'] == 'single_completion') == (
            completion_baseline[width]['completed_cycle_jumps'] == 1)
        selected = set()
        if width in (35, 50, 69):
            s = period - width + 1
            selected = {0, h - 1, h, s - 1, s, period - 1}
            selected = {t for t in selected if 0 <= t < period}
        captured, current, visits, last_terminal = {}, list(result['seed']['source']), 0, None
        for phase in range(period):
            if phase in selected:
                captured[phase] = tuple(current)
            if current[-1]:
                visits += 1
                last_terminal = phase
            reference.advance(current, 'ordinary')
            assert tuple(current) != result['seed']['source'] or phase == period - 1
        assert tuple(current) == result['seed']['source'] and visits == result['terminal_visits']
        if width >= 2:
            assert last_terminal == period - width + 1
        for phase, state in captured.items():
            residual, H = reference.erode(state)
            assert not residual
            s = period - width + 1
            assert (H <= period - phase if phase < s else H == period - phase + h)
            assert (H > period) == (s <= phase < h)
            large_samples.append({'width': width, 'phase': phase, 'erasure_clock': H})
        result['baseline_work'] = baseline[width]['work']
        controls.append(result)
        counter_work.update(result['work'])
    print('42 complete tail-first counters and large clock samples verified', flush=True)

    products = []
    P, Q = (2, 2, 0, 0), (1, 2, 1, 0)
    for blocks in range(1, 11):
        maps = set()
        for mask in range(1 << blocks):
            bits = [(mask >> j) & 1 for j in range(blocks)]
            source = sum((P + Q if bit else Q + P for bit in bits), ())
            orbit = reference.cycle(source)
            assert len(orbit) == 3 and all(x[-1] == 0 for x in orbit)
            for phase, labels, image in cycle_marker_maps(orbit, map_work):
                if phase:
                    continue
                index = {k: i for i, k in enumerate(labels)}
                ranked = tuple(index[k] for k in image)
                expected = [0]
                for j, bit in enumerate(bits):
                    a = 3 * j
                    expected.extend((a + 1, a + 1, a + 3) if bit else (a, a + 2, a + 3))
                assert ranked == tuple(expected)
                maps.add(ranked)
        assert len(maps) == 1 << blocks
        products.append({'blocks': blocks, 'width': 8 * blocks,
                         'positive_balanced_labels': 3 * blocks,
                         'distinct_maps': len(maps), 'period': 3})

    return {'result': 'Canonical loop markers vanish except in a final short window',
            'counter_caps': {'erasure_sweeps': 2_000_000, 'assembly_sweeps': 1_000_000},
            'independent_unknown_clock_cap': 2_000_000,
            'complete_domain': rows, 'observed_ranked_map_counts': {
                b: len(value) for b, value in observed.items()},
            'complete_small_chain_realizations': [
                {'positive_labels': b, 'ranked_map': ranked, **witness}
                for b in (1, 2, 3) for ranked, witness in sorted(observed[b].items())],
            'canonical_all_phase_checks': canonical_phases,
            'tail_first_counters': controls, 'counter_work': dict(counter_work),
            'large_clock_samples': large_samples, 'binary_product_checks': products,
            'map_analysis_work': map_work, 'independent_reference_work': dict(reference.work),
            'erasure_classifier_work': classifier.statistics(),
            'fixture_sha256': {name: sha256((here / name).read_bytes()).hexdigest() for name in fixture_paths},
            'source_sha256': {name: sha256((here / name).read_bytes()).hexdigest() for name in (
                'canonical_loop_markers.py', 'test_canonical_loop_markers.py',
                'canonical_loop_marker_audit.py', 'completion_from_code.py',
                'arithmetic_return_family.py', 'erasure_marginal_clock.py',
                'eroding_prefix.py', 'snaperz.py', 'scalar_counter.py')},
            'limitations': [
                'The completed loop-map formulas use a period; they do not discover it.',
                'All root completion, suffix power, inverse-tail, and reference work is charged separately.',
                'Large-width phase-clock checks are samples; only widths through 30 have all-phase checks.',
                'The binary product family is silent and noncanonical, with explicit easy powers.',
                'The full Catalan monoid is realized only for chains with at most three positive labels in this audit.',
                'No subexponential canonical counter or general counting impossibility is proved.']}


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument('output')
    args = parser.parse_args()
    Path(args.output).write_text(json.dumps(audit(), indent=2) + '\n')
