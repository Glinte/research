"""Independent finite reconstruction audit and reused canonical grammar bounds."""

from collections import Counter
import hashlib
from itertools import accumulate
import json
from pathlib import Path

from arithmetic_return_family import inverse_sweep
from snaperz import states
from support_history import (AmbiguousHistory, grammar_bound, reconstruct,
                             separating_frames, support)


def observe(state, frames, work):
    rows = [support(state)]
    for _ in range(frames - 1):
        state = inverse_sweep(state)
        work['inverse_sweeps'] += 1
        work['inverse_gates'] += len(state) - 1
        rows.append(support(state))
    work['support_cells_read'] += len(state) * frames
    return tuple(rows)


def relabel(keys):
    ids, result = {}, []
    for key in keys:
        if key not in ids:
            ids[key] = len(ids)
        result.append(ids[key])
    return result, len(ids)


def separation_audit(max_width=12):
    rows, work = [], Counter()
    for n in range(1, max_width + 1):
        xs = list(states(n))
        index = {x: i for i, x in enumerate(xs)}
        following = [index[inverse_sweep(x)] for x in xs]
        work['catalogue_inverse_sweeps'] += len(xs)
        work['catalogue_inverse_gates'] += len(xs) * (n - 1)
        work['catalogue_states'] += len(xs)
        colors, count = relabel(support(x) for x in xs)
        work['support_cells_read'] += len(xs) * n
        frames, last_pair = 1, None
        sizes = [count]
        while count < len(xs):
            representatives = {}
            for i, color in enumerate(colors):
                work['alias_scan_entries'] += 1
                if color in representatives:
                    last_pair = (xs[representatives[color]], xs[i])
                    break
                representatives[color] = i
            colors, count = relabel((colors[i], colors[following[i]]) for i in range(len(xs)))
            work['refinement_keys'] += len(xs)
            frames += 1
            sizes.append(count)
            assert frames <= separating_frames(n)
        row = {'width': n, 'states': len(xs), 'uniform_proved_frames': separating_frames(n),
               'finite_optimal_frames': frames, 'classes_at_each_frame_count': sizes}
        if last_pair is not None:
            a = observe(last_pair[0], frames, work)
            b = observe(last_pair[1], frames, work)
            assert a[:-1] == b[:-1] and a[-1] != b[-1]
            assert reconstruct(a, work) == last_pair[0] and reconstruct(b, work) == last_pair[1]
            row['maximal_ambiguous_pair'] = last_pair
            row['common_frames'] = frames - 1
            row['first_different_masks'] = (a[-1], b[-1])
        rows.append(row)
    return {'widths': rows, 'work': dict(work),
            'scope': 'optimality only at audited widths; all-width bound has a separate proof'}


def decoder_audit(max_width=10):
    rows, generation, decoding = [], Counter(), Counter()
    for n in range(1, max_width + 1):
        count = 0
        for state in states(n):
            observed = observe(state, separating_frames(n), generation)
            assert reconstruct(observed, decoding) == state
            count += 1
        rows.append({'width': n, 'states_recovered': count, 'frames': separating_frames(n)})
    return {'widths': rows, 'literal_observation_work': dict(generation),
            'decoder_work': dict(decoding), 'decoder_physical_sweeps': 0}


def saved_job_audit():
    path = Path(__file__).with_name('results') / 'scalar-fibre-audit.json'
    raw = path.read_bytes()
    source = json.loads(raw)['normalized_canonical_exceptions']
    generation, decoding, rows = Counter(), Counter(), []
    for record in source['records']:
        state = tuple(record['collapsed_state'])
        observed = observe(state, separating_frames(len(state)), generation)
        assert all(row[-1] == 0 for row in observed)
        ambiguous = None
        for frames in range(1, len(observed) + 1):
            try:
                recovered = reconstruct(observed[:frames], decoding)
            except AmbiguousHistory as error:
                ambiguous = error.witnesses
                continue
            assert recovered == state
            break
        else:
            raise AssertionError('failed uniform reconstruction bound')
        if ambiguous is not None:
            assert ambiguous[0] != ambiguous[1]
            for alternative in ambiguous:
                assert sum(alternative) == len(state)
                assert all(mass >= i for i, mass in enumerate(accumulate(alternative), 1))
                assert observe(alternative, frames - 1, generation) == observed[:frames - 1]
        rows.append({'width': len(state), 'remaining_reference_clock': record['remaining_reference_clock'],
                     'source_state_sha256': hashlib.sha256(json.dumps(state).encode()).hexdigest(),
                     'uniform_frames': len(observed), 'minimum_unique_frames_for_this_state': frames,
                     'ambiguity_domain': 'all Catalan states, without an erodibility promise',
                     'previous_history_ambiguity_witnesses': ambiguous,
                     'all_observed_terminal_bits_zero': True,
                     'label_status': 'long clock reused from verified source; no long wait replayed'})
    return {'source': path.name, 'source_sha256': hashlib.sha256(raw).hexdigest(), 'jobs': rows,
            'literal_observation_work': dict(generation), 'adaptive_decoder_work': dict(decoding)}


def saved_grammar_bounds():
    path = Path(__file__).with_name('results') / 'inverse-silence-counting.json'
    raw = path.read_bytes()
    source = json.loads(raw)
    rows = []
    for record in source['scalar_fibre_coverage']:
        if record['status'] != 'complete':
            continue
        n, period = record['width'], record['period']
        rows.append({'width': n, 'reference_period': period, 'separating_frames': separating_frames(n),
                     'mask_concatenation_rules_at_least': grammar_bound(n, period),
                     'time_major_bit_rules_at_least': grammar_bound(n, period, serialized=True)})
    return {'source': path.name, 'source_sha256': hashlib.sha256(raw).hexdigest(), 'bounds': rows,
            'label_status': 'verified periods reused; lower bounds follow from the uniform theorem',
            'new_physical_sweeps': 0}


def audit():
    return {'scope': 'exact support observability and ordinary grammar size; no general counting-time lower bound',
            'finite_optimality': separation_audit(), 'reconstruction': decoder_audit(),
            'actual_long_wait_states': saved_job_audit(), 'canonical_grammar_bounds': saved_grammar_bounds(),
            'limitations': ['scalar terminal histories and separate per-cell grammars are not covered',
                            'conditional/arithmetic generators may escape the ordinary grammar bound',
                            'no exponential canonical-period growth or fast long-time update is proved']}


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument('output')
    args = parser.parse_args()
    Path(args.output).write_text(json.dumps(audit(), indent=2) + '\n')
