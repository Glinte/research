"""Exact terminal-history quotient and erodible nonobservability witnesses.

Doubling refinement reaches an invariant partition, so the resulting
equivalence is equality of infinite histories on the enumerated domain.
Every state, successor, label table, and erasure-classifier step is charged.
"""

from collections import Counter
import json
from pathlib import Path

from eroding_prefix import ErasureClassifier
from snaperz import states, sweep


class TerminalPartition:
    def __init__(self, domain):
        self.domain = list(domain)
        index = {x: i for i, x in enumerate(self.domain)}
        self.jumps = [[index[sweep(x)] for x in self.domain]]
        self.labels = [[x[-1] for x in self.domain]]
        self.refinement_pairs = 0
        count = len(set(self.labels[-1]))
        while True:
            old, jump = self.labels[-1], self.jumps[-1]
            pairs = [(old[i], old[jump[i]]) for i in range(len(self.domain))]
            self.refinement_pairs += len(pairs)
            order = {pair: i for i, pair in enumerate(sorted(set(pairs)))}
            if len(order) == count:
                break
            count = len(order)
            self.labels.append([order[pair] for pair in pairs])
            self.jumps.append([jump[i] for i in jump])
        self.classes = count
        self.window = 2**(len(self.labels)-1)

    def common_history_length(self, left, right):
        if self.labels[-1][left] == self.labels[-1][right]:
            return None  # Equal infinite histories in this finite domain.
        length = 0
        for k in reversed(range(len(self.labels))):
            if self.labels[k][left] == self.labels[k][right]:
                length += 2**k
                left, right = self.jumps[k][left], self.jumps[k][right]
        return length


def audit_width(width, classifier):
    from cubic_boolean_invariants import second_color
    from template_synthesis import prefix_color
    partition = TerminalPartition(states(width))
    domain = partition.domain
    classification = [classifier.classify(x) for x in domain]
    tails_by_label, labels_by_tail, erodible = {}, {}, 0
    sizes = Counter(partition.labels[-1])
    erodible_sizes, root_color_sizes = Counter(), Counter()
    collision = None
    for i, x in enumerate(domain):
        core, _ = classification[i]
        erodible += core == 0
        tail = x[core:]
        label = partition.labels[-1][i]
        if core == 0:
            erodible_sizes[label] += 1
            if width >= 4 and prefix_color(x[:3]) == second_color(x) == 0:
                root_color_sizes[label] += 1
        if label in tails_by_label and tails_by_label[label] != tail and collision is None:
            collision = {'state': x, 'residual': tail,
                         'other_residual': tails_by_label[label], 'label': label}
        tails_by_label.setdefault(label, tail)
        if tail in labels_by_tail:
            assert labels_by_tail[tail] == label  # Proved autonomous-tail factor.
        labels_by_tail[tail] = label

    # Adjacent distinct lexicographic histories give the longest common
    # prefix with any competitor. Erodible singleton classes have no ties.
    ordered = sorted(range(len(domain)), key=lambda i: partition.labels[-1][i])
    largest_window, short_erasure_counterexample = 0, None
    best_numerator, best_denominator = 0, 1
    erodible_alias = None
    for position, i in enumerate(ordered):
        core, emptying = classification[i]
        if core:
            continue
        for p in (position-1, position+1):
            if not 0 <= p < len(ordered):
                continue
            j = ordered[p]
            shared = partition.common_history_length(i, j)
            if shared is None:
                if erodible_alias is None:
                    erodible_alias = {'state': domain[i], 'other_state': domain[j]}
                continue
            if sizes[partition.labels[-1][i]] > 1:
                continue  # This state has no finite distinguishing window.
            needed = shared+1
            largest_window = max(largest_window, needed)
            if needed > emptying and needed*best_denominator > best_numerator*emptying:
                best_numerator, best_denominator = needed, emptying
                short_erasure_counterexample = {
                    'state': domain[i], 'other_state': domain[j],
                    'erasure_time': emptying, 'other_core_width': classification[j][0],
                    'matching_initial_bits': shared, 'first_different_bit_index': shared,
                    'required_prefix_length': needed,
                }
    return {
        'width': width, 'states': len(domain), 'infinite_history_classes': partition.classes,
        'erodible_states': erodible, 'distinct_residual_tails': len(labels_by_tail),
        'history_classes_equal_residual_tails': collision is None,
        'residual_collision': collision, 'erodible_alias': erodible_alias,
        'ambiguous_erodible_classes': sum(size > 1 for size in erodible_sizes.values()),
        'erodible_states_in_ambiguous_classes': sum(size for size in erodible_sizes.values() if size > 1),
        'ambiguous_joint_root_color_classes': sum(size > 1 for size in root_color_sizes.values()) if width >= 4 else None,
        'largest_singleton_erodible_distinguishing_window': largest_window,
        'erasure_time_is_not_a_window_bound': short_erasure_counterexample,
        'work': {'physical_successor_sweeps': len(domain),
                 'physical_successor_gates': len(domain)*(width-1),
                 'refinement_pairs': partition.refinement_pairs,
                 'retained_label_entries': sum(map(len, partition.labels)),
                 'retained_jump_entries': sum(map(len, partition.jumps)),
                 'stabilized_prefix_length': partition.window},
    }


def closed_cycle(state):
    root, state = tuple(state), tuple(state)
    orbit, seen = [], set()
    while state not in seen:
        seen.add(state)
        orbit.append(state)
        state = sweep(state)
    assert state == root
    return orbit


def exact_controls():
    from first_deletion_obstruction import literal_event
    from template_synthesis import prefix_color
    from cubic_boolean_invariants import second_color
    classifier = ErasureClassifier()
    seeds = ((1, 2, 0, 1, 2, 0, 2, 0, 1, 1, 1, 1),
             (1, 1, 3, 0, 1, 0, 2, 0, 1, 1, 1, 1))
    # Start just after the first of two consecutive terminal ones: both
    # next-deletion clocks are then 52, so the counterexample includes a gap.
    pair = tuple(sweep(x) for x in seeds)
    cycles = [closed_cycle(x) for x in pair]
    assert len(cycles[0]) == len(cycles[1]) == 53
    assert set(cycles[0]).isdisjoint(cycles[1])
    word = tuple(x[-1] for x in cycles[0])
    assert word == tuple(x[-1] for x in cycles[1])
    records = []
    for x in pair:
        core, emptying = classifier.classify(x)
        assert core == 0
        elapsed, endpoint = literal_event(x, 53)
        records.append({'state': x, 'erasure_time': emptying,
                        'first_deletion_time': elapsed, 'first_deletion_endpoint': endpoint[:-1],
                        'chi': prefix_color(x[:3]), 'eta': second_color(x)})
    assert records[0]['first_deletion_time'] == records[1]['first_deletion_time'] == 52
    assert records[0]['first_deletion_endpoint'] != records[1]['first_deletion_endpoint']
    hidden = (1, 1, 2, 1, 1, 0, 1, 2, 1, 1, 1, 0)
    orbit = closed_cycle(hidden)
    bits = tuple(x[-1] for x in orbit)
    period = next(k for k in range(1, len(bits)+1) if len(bits) % k == 0
                  and all(value == bits[i % k] for i, value in enumerate(bits)))
    assert len(orbit) == 146 and period == 73
    assert classifier.classify(hidden)[0] == 0
    return {'identical_history_different_cycles': {'width': 12, 'states': records,
                    'both_state_periods': 53, 'common_terminal_word': ''.join(map(str, word))},
            'terminal_period_misses_a_state_phase': {'width': 12, 'state': hidden,
                    'state_period': len(orbit), 'terminal_period': period,
                    'different_state_after_terminal_period': orbit[period],
                    'erasure_time': classifier.classify(hidden)[1],
                    'chi': prefix_color(hidden[:3]), 'eta': second_color(hidden),
                    'primitive_terminal_word': ''.join(map(str, bits[:period]))},
            'work': {'full_cycle_sweeps': sum(map(len, cycles))+len(orbit),
                     'phase_selection_sweeps': len(seeds), 'first_event_sweeps': 104,
                     'erasure_classifier': classifier.statistics()}}


def audit(max_width=13):
    classifier = ErasureClassifier()
    rows = [audit_width(n, classifier) for n in range(1, max_width+1)]
    return {'scope': 'exact infinite-history equivalence on each enumerated finite Catalan domain',
            'observation': 'terminal coordinate at times t=0,1,2,... under the ordinary closed sweep',
            'rows': rows, 'erasure_classifier_work': classifier.statistics(),
            'exact_counterexamples': exact_controls(),
            'limitations': ['residual-tail observability holds through width eleven but fails at width twelve',
                            'the counterexamples are erodible but outside the joint root-color restriction',
                            'no canonical terminal-period or observability conclusion follows',
                            'explicit state-space construction is exponential and is not a counting algorithm']}


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument('output')
    parser.add_argument('--max-width', type=int, default=13)
    args = parser.parse_args()
    Path(args.output).write_text(json.dumps(audit(args.max_width), indent=2)+'\n')
