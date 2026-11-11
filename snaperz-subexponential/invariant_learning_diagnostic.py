"""Post hoc checks of the frozen invariant pilot; no further neural fitting.

Reuses its selected checkpoint. Widths 12/13 are now development data for
this diagnostic, not an independent confirmation of a new model choice.
"""

import hashlib
import json
from pathlib import Path

import numpy as np
from sklearn.tree import DecisionTreeClassifier, export_text
import torch

from invariant_learning import (FEATURE_NAMES, InvariantGRU, dataset, encode,
                                predict, rule_features, variance_components)
from suffix_factor_obstruction import suffix_components


def threshold_components(values, lengths):
    intervals, position = [], 0
    for length in lengths:
        group = values[position:position+length]
        position += length
        intervals.append((float(min(group)), float(max(group))))
    assert position == len(values)
    intervals.sort()
    end, components, gaps = -float('inf'), 0, []
    for lo, hi in intervals:
        if lo > end:
            if components:
                gaps.append([end, lo])
            components += 1
        end = max(end, hi)
    return {'cycle_interval_components': components, 'separating_gaps': gaps,
            'nonconstant_exact_threshold_exists_on_computed_values': components > 1}


def simplified_rule(s):
    """The fitted depth-four tree, with branches having equal leaves removed."""
    if s[-1] == 0:
        return s[-2] <= 1 or (s[-4] >= 2 and s.count(1) <= 1)
    height = 0
    contacts = 0
    for v in s:
        height += v-1
        contacts += height == 0
    right6 = s[-7] if len(s) >= 7 else -1
    return contacts >= 6 and right6 <= 0 and max(s) <= 2


def audit():
    source = Path(__file__).with_name('results')/'invariant-learning.json'
    raw = source.read_bytes()
    saved = json.loads(raw)
    groups, record = dataset()
    assert record['state_digest'] == saved['dataset']['state_digest']
    torch.set_num_threads(2)
    model = InvariantGRU()
    model.load_state_dict({k: torch.tensor(v) for k, v in saved['selected_model_state'].items()})
    train_widths = saved['manifest']['training_widths']
    training_states = [s for n in train_widths for o in groups[n] for s in o]
    training_values = np.concatenate([predict(model, encode(groups[n])) for n in train_widths])
    threshold = saved['distilled_rule']['threshold_from_training']
    weights = [1/(len(train_widths)*len(groups[n])*len(o))
               for n in train_widths for o in groups[n] for s in o]
    options = saved['manifest']['distillation']
    rule = DecisionTreeClassifier(**{k: options[k] for k in ('max_depth', 'min_samples_leaf', 'random_state')})
    rule.fit([rule_features(s) for s in training_states], training_values >= threshold, sample_weight=weights)
    assert export_text(rule, feature_names=FEATURE_NAMES, decimals=6) == saved['distilled_rule']['text']
    rows = []
    for n in range(6, 14):
        orbits = groups[n]
        lengths = list(map(len, orbits))
        samples = [s for o in orbits for s in o]
        values = predict(model, encode(orbits))
        neural = variance_components(values, lengths)
        old = next(r for r in (saved['seeds'][saved['selected_seed']]['training']['by_width']
                              +saved['seeds'][saved['selected_seed']]['validation']['by_width']
                              +saved['selected_test']['by_width']) if r['width'] == n)
        assert abs(neural['within_fraction']-old['within_fraction']) < 1e-7
        bits = np.array([simplified_rule(s) for s in samples], dtype=int)
        assert np.array_equal(bits, rule.predict([rule_features(s) for s in samples]).astype(int))
        changed = sum(simplified_rule(o[i]) != simplified_rule(o[(i+1) % len(o)])
                      for o in orbits for i in range(len(o)))
        original = next(r for r in saved['distilled_rule']['exact_scores'] if r['width'] == n)
        assert int(bits.sum()) == original['one_states'] and changed == original['changed_edges']
        baselines = {
            'terminal_zero': [int(s[-1] == 0) for s in samples],
            'terminal_zero_with_penultimate_at_most_one': [int(s[-1] == 0 and s[-2] <= 1) for s in samples],
        }
        rows.append({'width': n, 'states': len(samples), 'cycles': len(orbits),
                     'neural': neural, 'threshold_test': threshold_components(values, lengths),
                     'post_hoc_baselines': {name: variance_components(v, lengths) for name, v in baselines.items()},
                     'simplified_rule_one_states': int(bits.sum()),
                     'simplified_rule_changed_edges': changed,
                     'suffix_graphs': [suffix_components(orbits, k) for k in range(1, n)]})
    return {'status': 'post hoc diagnostic; no independent new test set',
            'source_sha256': hashlib.sha256(raw).hexdigest(),
            'regenerated_dataset': record, 'rows': rows,
            'diagnostic_work': {'checkpoint_state_evaluations': len(training_states)+sum(r['states'] for r in rows),
                                'reconstructed_tree_fit_rows': len(training_states),
                                'pointwise_tree_simplification_checks': sum(r['states'] for r in rows),
                                'suffix_graph_edge_checks': sum(g['edge_union_attempts'] for r in rows for g in r['suffix_graphs']),
                                'scope': 'regenerated data work is separate; original tree reconstructed with unchanged parameters, not a new candidate search'},
            'limitations': ['finite threshold test uses the saved floating-point evaluations, not a real-arithmetic neural certificate',
                            'connected restricted-domain suffix graphs are finite evidence, not an all-width erodible theorem',
                            'baseline choices followed inspection of the fitted tree; they are not prespecified competitors',
                            'no larger neural model or new training run was selected from this diagnostic']}


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument('output')
    args = parser.parse_args()
    Path(args.output).write_text(json.dumps(audit(), indent=2)+'\n')
