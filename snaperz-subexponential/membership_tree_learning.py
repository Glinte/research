"""A frozen supervised pilot whose candidate predicates are exactly countable.

All root laps used for labels are charged. Negatives are proved erodible
and inside the sixteen-zero suspension by their root-block construction.
Widths, including their entire canonical cycles, are held out together.
"""

from collections import Counter
import hashlib
import json
import math
from pathlib import Path
import random
import time

import numpy as np
import sklearn
from sklearn.tree import DecisionTreeClassifier

from canonical_membership import normalize_to_section
from countable_membership import (count_tree, feature_value, invariant_tree, predict,
                                  root_color_tree)
from scalar_counter import _advance


MANIFEST = {
    'seed': 20261107,
    'training_widths': list(range(20, 37)),
    'validation_widths': [37, 38, 40],
    'test_widths': [39, 41, 42, 43, 44, 50],
    'samples_per_class_per_width': 256,
    'root_sweep_cap': 5000000,
    'negative_attempt_cap': 16384,
    'feature_window': 32,
    'leaf_caps': [8, 32, 128, 512, 2048],
    'training_weights': 'equal widths and classes, then equal rows within each',
    'selection': 'minimum mean per-width balanced validation error, then node count',
    'negative_distribution': 'root compositions in the section, shifted within one excursion',
}


def sample_width(width, rng):
    budget, sample_size = MANIFEST['root_sweep_cap'], MANIFEST['samples_per_class_per_width']
    root = (width,)+(0,)*(width-1)
    state, section, reservoir, terminal = list(root), set(), [], 0
    for elapsed in range(budget):
        if state[0] >= 17 and not any(state[1:17]):
            section.add(tuple(state))
        if elapsed < sample_size:
            reservoir.append(tuple(state))
        else:
            replace = rng.randrange(elapsed+1)
            if replace < sample_size:
                reservoir[replace] = tuple(state)
        terminal += state[-1]
        _advance(state)
        if state[0] == width:
            period = elapsed+1
            break
    else:
        raise RuntimeError('root lap exceeded its cap; no completed membership labels')

    work = Counter(root_sweeps=period, root_gates=period*(width-1),
                   reservoir_random_draws=max(0, period-sample_size))
    negatives = set()
    for _ in range(MANIFEST['negative_attempt_cap']):
        work['negative_seed_attempts'] += 1
        # Every concatenation of roots is erodible, by the proved
        # root-append identity. Its first block has width >=17.
        first = rng.randrange(17, width)
        composition, start, remaining = [first], [first]+[0]*(first-1), width-first
        while remaining:
            block = rng.randrange(1, remaining+1)
            composition.append(block)
            start.extend([block]+[0]*(block-1))
            remaining -= block
        if tuple(start) in section:
            work['canonical_seed_rejections'] += 1
            continue
        # This is a section point absent from the complete canonical
        # section set, so its entire orbit is noncanonical. The next
        # first return is exactly first+450 physical sweeps later.
        offset = rng.randrange(first+450)
        for _ in range(offset):
            _advance(start)
        work['negative_shift_sweeps'] += offset
        work['negative_shift_gates'] += offset*(width-1)
        negatives.add(tuple(start))
        if len(negatives) >= sample_size:
            break
    if len(negatives) < sample_size:
        raise RuntimeError('negative sampling cap reached; do not change the frozen experiment')
    record = {'width': width, 'period': period, 'terminal_one_states': terminal,
              'canonical_section_states': len(section), 'positive_samples': len(reservoir),
              'negative_samples': len(negatives), 'work': dict(work)}
    return reservoir, sorted(negatives), section, record


def export_tree(model, features):
    nodes = []
    for index in range(model.tree_.node_count):
        if model.tree_.children_left[index] < 0:
            nodes.append({'label': int(model.classes_[np.argmax(model.tree_.value[index][0])])})
        else:
            nodes.append({'feature': int(model.tree_.feature[index]),
                          'threshold': math.floor(model.tree_.threshold[index]),
                          'left': int(model.tree_.children_left[index]),
                          'right': int(model.tree_.children_right[index])})
    return {'features': features, 'nodes': nodes}


def main(destination):
    started, rng = time.monotonic(), random.Random(MANIFEST['seed'])
    widths = sorted(MANIFEST['training_widths']+MANIFEST['validation_widths']+MANIFEST['test_widths'])
    features = [['width', 0]]
    features += [[kind, k] for kind in ('left', 'right') for k in range(MANIFEST['feature_window'])]
    features += [[kind, k] for kind in ('prefix', 'suffix') for k in range(1, MANIFEST['feature_window']+1)]
    groups, records, section50 = {}, [], None
    for width in widths:
        yes, no, section, record = sample_width(width, rng)
        groups[width] = (yes+no, np.asarray([1]*len(yes)+[0]*len(no)))
        records.append(record)
        if width == 50:
            section50 = section
        print(f'labels n={width}: p={record["period"]}, section={len(section)}, negatives={len(no)}', flush=True)
    matrices = {n: np.asarray([[feature_value(x, f) for f in features] for x in group[0]])
                for n, group in groups.items()}
    train_x = np.concatenate([matrices[n] for n in MANIFEST['training_widths']])
    train_y = np.concatenate([groups[n][1] for n in MANIFEST['training_widths']])
    weights = np.concatenate([np.full(len(groups[n][1]), 1/len(groups[n][1]))
                              for n in MANIFEST['training_widths']])

    def score(model, requested):
        rows = []
        for n in requested:
            predicted, labels = model.predict(matrices[n]), groups[n][1]
            fn = float(np.mean(predicted[labels == 1] == 0))
            fp = float(np.mean(predicted[labels == 0] == 1))
            rows.append({'width': n, 'false_negative_rate': fn, 'false_positive_rate': fp,
                         'balanced_error': (fn+fp)/2})
        return rows

    candidates = []
    for cap in MANIFEST['leaf_caps']:
        model = DecisionTreeClassifier(max_leaf_nodes=cap, random_state=MANIFEST['seed'])
        model.fit(train_x, train_y, sample_weight=weights)
        validation = score(model, MANIFEST['validation_widths'])
        error = sum(row['balanced_error'] for row in validation)/len(validation)
        candidates.append((error, model.tree_.node_count, model, cap, validation))
    selected = min(candidates, key=lambda row: row[:2])
    model, tree = selected[2], export_tree(selected[2], features)
    # No model or threshold is changed after accessing the held-out test results.
    tests = score(model, MANIFEST['test_widths'])
    exact_counts, edge_witnesses, verification_work = [], [], Counter()
    for record in records:
        n = record['width']
        counted = count_tree(tree, n)
        exact_counts.append({'width': n, 'predicted_counts': counted,
                             'true_period': record['period'],
                             'true_terminal_one_states': record['terminal_one_states'],
                             'period_matches': counted['states'] == record['period'],
                             'terminal_count_matches': counted['terminal_one_states'] == record['terminal_one_states']})
        assert all(predict(tree, x) == model.predict(matrices[n][i:i+1])[0]
                   for i, x in enumerate(groups[n][0]))
        for x in groups[n][0]:
            after = list(x)
            _advance(after)
            verification_work['sampled_edge_sweeps'] += 1
            verification_work['sampled_edge_gates'] += n-1
            if predict(tree, x) != predict(tree, after):
                edge_witnesses.append({'width': n, 'state': x, 'next_state': after,
                                      'before_label': predict(tree, x), 'after_label': predict(tree, after)})
                break
    source = Path(__file__).with_name('results')/'histogram-obstruction.json'
    source_bytes = source.read_bytes()
    pair = json.loads(source_bytes)['actual_long_wait_collision']['selected_collision']
    hard = []
    for key in ('original_state', 'alternative_state'):
        state = pair[key]
        normalized = normalize_to_section(state, 16)
        assert normalized['status'] == 'in_suspension'
        label = tuple(normalized['section_state']) in section50
        assert label == (key == 'original_state')
        hard.append({'source_key': key, 'state': state, 'canonical': label,
                     'predicted': predict(tree, state), 'normalization': normalized})
    control = root_color_tree()
    result = {
        'manifest': MANIFEST, 'sklearn_version': sklearn.__version__, 'numpy_version': np.__version__,
        'dataset': records, 'source_collision_sha256': hashlib.sha256(source_bytes).hexdigest(),
        'model_selection': [{'leaf_cap': cap, 'nodes': nodes, 'validation_error': err,
                             'validation': validation} for err, nodes, _, cap, validation in candidates],
        'selected_leaf_cap': selected[3], 'selected_tree': tree,
        'training': score(model, MANIFEST['training_widths']), 'test': tests,
        'exact_candidate_counts': exact_counts, 'noninvariant_edge_witnesses': edge_witnesses,
        'saved_width_50_pair': hard,
        'known_color_control': {'width': 50, 'counts': count_tree(control, 50),
                                'invariance': invariant_tree(control, 50)},
        'selected_exact_invariance_check': invariant_tree(tree, 20, transition_limit=2000000),
        'learning_and_readout_work': {
            'feature_rows': sum(len(group[0]) for group in groups.values()),
            'feature_entries': sum(matrix.size for matrix in matrices.values()),
            'training_fit_row_exposures': len(train_y)*len(candidates),
            'export_equivalence_rows': sum(len(group[0]) for group in groups.values()),
            **dict(verification_work)},
        'elapsed_seconds': time.monotonic()-started,
        'limitations': ['Training labels use complete root laps; no cheap constructor is implied.',
                        'The negative distribution is constructive and biased, not all noncanonical states.',
                        'Exact counts describe the raw tree; they do not intersect it with the erodible suspension.',
                        'Within-promise classification errors also reject the tree combined with those filters.',
                        'No held-out accuracy or matching pair of counts proves canonical membership.',
                        'An invariant accepted set may contain other cycles.',
                        'DP ledgers count cells and candidate transitions, not all Python or bit operations.']}
    base = Path(__file__).parent
    result['source_sha256'] = {name: hashlib.sha256((base/name).read_bytes()).hexdigest()
                               for name in ['membership_tree_learning.py', 'countable_membership.py',
                                            'scalar_counter.py', 'canonical_membership.py']}
    Path(destination).write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps({'selected_leaf_cap': selected[3], 'validation_error': selected[0],
                      'test': tests, 'matching_periods': sum(r['period_matches'] for r in exact_counts),
                      'noninvariant_widths': len(edge_witnesses),
                      'hard_pair_predictions': [r['predicted'] for r in hard],
                      'control': result['known_color_control'], 'seconds': result['elapsed_seconds']}, indent=2))


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument('output')
    main(parser.parse_args().output)
