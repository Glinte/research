"""Bounded invariant discovery on complete erodible joint-color-zero cycles.

The learner proposes a scalar, not a counting oracle. Full-cycle variation
and exact changes of a distilled Boolean rule are the independent targets.
All domain enumeration and membership work are charged separately.
"""

from collections import Counter
import copy
import hashlib
import json
from pathlib import Path
import time

import numpy as np
import sklearn
from sklearn.tree import DecisionTreeClassifier, export_text
import torch
from torch import nn

from arithmetic_return_family import inverse_sweep
from cubic_boolean_invariants import second_color
from eroding_prefix import ErasureClassifier
from snaperz import states, sweep
from template_synthesis import prefix_color


MANIFEST = {
    'domain': 'erodible Catalan states with chi=eta=0',
    'training_widths': [6, 7, 8, 9, 10], 'validation_widths': [11],
    'test_widths': [12, 13],
    'holdout_scope': 'held out from this fit; small Catalan domains were used in earlier research',
    'seeds': [0, 1, 2], 'epochs': 300,
    'architecture': 'bidirectional GRU hidden 16; concatenate final hidden states; Linear(32,1)',
    'token_features': ['occupancy/width', 'log1p(occupancy)', 'zero', 'one', 'two',
                       'relative_position', 'prefix_surplus/width'],
    'optimizer': 'Adam', 'learning_rate': 0.003, 'gradient_norm_cap': 5,
    'training_weights': 'equal widths, equal cycles per width, equal states per cycle',
    'loss': 'within/(total+1e-6) + relu(1-sqrt(total+1e-6))^2 + mean^2',
    'checkpoint_selection': 'smallest complete-cycle within/total variance on validation, then epoch, then seed',
    'collapse_threshold': 1e-8,
    'distillation': {'max_depth': 4, 'min_samples_leaf': 8, 'random_state': 0,
                     'threshold': 'median scalar over training rows only'},
    'stopping_rule': 'one frozen fit; no architecture or feature tuning after holdout results',
    'success': 'a nonconstant distilled rule conserved exactly on the checked domains, followed by a uniform proof and counting consequence',
}


def dataset(max_width=13):
    classifier = ErasureClassifier()
    groups, records, work = {}, [], Counter()
    digest = hashlib.sha256()
    for n in range(4, max_width+1):
        seen, kept, core_cycles = set(), [], Counter()
        enumerated = 0
        for x in states(n):
            enumerated += 1
            if prefix_color(x[:3]) or second_color(x) or x in seen:
                continue
            orbit, y = [], x
            while y not in seen:
                seen.add(y)
                orbit.append(y)
                y = sweep(y)
                work['cycle_forward_sweeps'] += 1
                work['cycle_forward_gates'] += n-1
            assert y == x
            core, _ = classifier.classify(x)
            core_cycles[core] += 1
            if core:
                continue
            assert all(prefix_color(s[:3]) == second_color(s) == 0 for s in orbit)
            for i, s in enumerate(orbit):
                assert inverse_sweep(orbit[(i+1) % len(orbit)]) == s
                work['independent_inverse_sweeps'] += 1
                work['independent_inverse_gates'] += n-1
                digest.update(bytes((n,))+bytes(s))
            kept.append(tuple(orbit))
        work['Catalan_states_enumerated'] += enumerated
        groups[n] = kept
        records.append({'width': n, 'all_Catalan_states_enumerated': enumerated,
                        'joint_color_states': len(seen),
                        'joint_color_cycles_by_core': dict(core_cycles),
                        'erodible_cycles': len(kept),
                        'erodible_states': sum(map(len, kept)),
                        'cycle_lengths': [len(o) for o in kept]})
        print(f'dataset width {n}: {len(kept)} cycles, {sum(map(len, kept))} retained states', flush=True)
    return groups, {'widths': records, 'state_digest': digest.hexdigest(),
                    'generation_work': dict(work),
                    'erasure_membership_work': classifier.statistics()}


def variance_components(values, lengths):
    """Equal-cycle population variances, rather than equal-row variances."""
    values = np.asarray(values, dtype=np.float64)
    if sum(lengths) != len(values) or not lengths or min(lengths) < 1:
        raise ValueError('positive cycle lengths must partition the values')
    groups = np.split(values, np.cumsum(lengths)[:-1])
    means = np.array([g.mean() for g in groups])
    within = float(np.mean([g.var() for g in groups]))
    between = float(means.var())
    total = within+between
    return {'mean': float(means.mean()), 'within': within, 'between': between,
            'total': total, 'within_fraction': within/total if total > MANIFEST['collapse_threshold'] else None,
            'maximum_cycle_range': float(max(np.ptp(g) for g in groups))}


def encode(orbits):
    samples = [s for o in orbits for s in o]
    n = len(samples[0])
    x = np.empty((len(samples), n, 7), dtype=np.float32)
    for j, s in enumerate(samples):
        height = 0
        for i, v in enumerate(s):
            height += v-1
            x[j, i] = (v/n, np.log1p(v), v == 0, v == 1, v == 2, (i+1)/n, height/n)
    lengths = [len(o) for o in orbits]
    ids = torch.repeat_interleave(torch.arange(len(lengths)), torch.tensor(lengths))
    return torch.from_numpy(x), ids, torch.tensor(lengths, dtype=torch.float32)


class InvariantGRU(nn.Module):
    def __init__(self):
        super().__init__()
        self.gru = nn.GRU(7, 16, batch_first=True, bidirectional=True)
        self.readout = nn.Linear(32, 1)

    def forward(self, x):
        _, h = self.gru(x)
        return self.readout(torch.cat((h[0], h[1]), dim=1)).squeeze(1)


def loss_for_width(values, ids, lengths):
    means = torch.zeros_like(lengths).scatter_add_(0, ids, values)/lengths
    residual = values-means[ids]
    within = (torch.zeros_like(lengths).scatter_add_(0, ids, residual.square())/lengths).mean()
    between = (means-means.mean()).square().mean()
    total = within+between
    return within/(total+1e-6)+torch.relu(1-torch.sqrt(total+1e-6)).square()+means.mean().square()


def predict(model, encoded):
    model.eval()
    with torch.no_grad():
        return np.concatenate([model(encoded[0][i:i+1024]).numpy()
                               for i in range(0, len(encoded[0]), 1024)])


def score(model, encoded, widths):
    rows = []
    for n in widths:
        values = predict(model, encoded[n])
        rows.append({'width': n, 'states': len(values), 'cycles': len(encoded[n][2]),
                     **variance_components(values, encoded[n][2].int().tolist())})
    fractions = [r['within_fraction'] for r in rows]
    return {'by_width': rows,
            'selection_score': float(np.mean(fractions)) if all(v is not None for v in fractions) else None}


def rule_features(state):
    n, height, heights = len(state), 0, []
    for v in state:
        height += v-1
        heights.append(height)
    return ([n]+[state[i] if i < n else -1 for i in range(8)]
            +[state[-i-1] if i < n else -1 for i in range(8)]
            +[heights[i] if i < n else -1 for i in range(8)]
            +[sum(v == a for v in state) for a in range(3)]
            +[max(state), sum(h == 0 for h in heights),
              sum((a == 0) != (b == 0) for a, b in zip(state, state[1:]))])


FEATURE_NAMES = (['width']+[f'left_{i}' for i in range(8)]
                 +[f'right_{i}' for i in range(8)]+[f'height_{i}' for i in range(8)]
                 +['zero_count', 'one_count', 'two_count', 'max_occupancy', 'contacts', 'support_changes'])


def exact_rule_score(rule, groups):
    rows = []
    for n, orbits in groups.items():
        samples = [s for o in orbits for s in o]
        output = rule.predict([rule_features(s) for s in samples]).astype(int)
        position, changed, mixed, witnesses = 0, 0, 0, []
        for orbit in orbits:
            bits = output[position:position+len(orbit)]
            position += len(orbit)
            mixed += int(min(bits) != max(bits))
            for i, b in enumerate(bits):
                j = (i+1) % len(bits)
                if b != bits[j]:
                    changed += 1
                    if len(witnesses) < 2:
                        witnesses.append({'input': orbit[i], 'output': orbit[j],
                                          'rule_input': int(b), 'rule_output': int(bits[j])})
        rows.append({'width': n, 'states': len(output), 'cycles': len(orbits),
                     'one_states': int(output.sum()), 'nonconstant': bool(min(output) != max(output)),
                     'changed_edges': changed, 'mixed_cycles': mixed,
                     'exact_nonconstant_invariant': changed == 0 and min(output) != max(output),
                     'witnesses': witnesses})
    return rows


def train(groups, dataset_record):
    started = time.monotonic()
    torch.set_num_threads(2)
    torch.use_deterministic_algorithms(True)
    widths = MANIFEST['training_widths']+MANIFEST['validation_widths']+MANIFEST['test_widths']
    encoded = {n: encode(groups[n]) for n in widths}
    histories, candidates = [], []
    for seed in MANIFEST['seeds']:
        torch.manual_seed(seed)
        model = InvariantGRU()
        optimizer = torch.optim.Adam(model.parameters(), lr=MANIFEST['learning_rate'])
        history, best = [], None
        for epoch in range(1, MANIFEST['epochs']+1):
            model.train()
            optimizer.zero_grad()
            loss = sum(loss_for_width(model(encoded[n][0]), *encoded[n][1:])
                       for n in MANIFEST['training_widths'])/len(MANIFEST['training_widths'])
            loss.backward()
            nn.utils.clip_grad_norm_(model.parameters(), MANIFEST['gradient_norm_cap'])
            optimizer.step()
            validation = score(model, encoded, MANIFEST['validation_widths'])
            value = validation['selection_score']
            history.append({'epoch': epoch, 'loss': float(loss.detach()), 'validation_within_fraction': value})
            if value is not None and (best is None or (value, epoch) < (best['value'], best['epoch'])):
                best = {'value': value, 'epoch': epoch, 'state': copy.deepcopy(model.state_dict())}
            if epoch % 50 == 0:
                print(f'seed {seed}, epoch {epoch}, validation within fraction {value:.6f}', flush=True)
        if best is None:
            raise RuntimeError('all checkpoints collapsed; no invariant conclusion')
        model.load_state_dict(best['state'])
        histories.append({'seed': seed, 'selected_epoch': best['epoch'],
                          'training': score(model, encoded, MANIFEST['training_widths']),
                          'validation': score(model, encoded, MANIFEST['validation_widths']),
                          'history': history})
        candidates.append((best['value'], best['epoch'], seed, model))
    _, epoch, seed, model = min(candidates, key=lambda row: row[:3])
    train_states = [s for n in MANIFEST['training_widths'] for o in groups[n] for s in o]
    train_scores = np.concatenate([predict(model, encoded[n]) for n in MANIFEST['training_widths']])
    threshold = float(np.median(train_scores))
    weights = [1/(len(MANIFEST['training_widths'])*len(groups[n])*len(o))
               for n in MANIFEST['training_widths'] for o in groups[n] for s in o]
    options = MANIFEST['distillation']
    rule = DecisionTreeClassifier(**{k: options[k] for k in ('max_depth', 'min_samples_leaf', 'random_state')})
    rule.fit([rule_features(s) for s in train_states], train_scores >= threshold, sample_weight=weights)
    exact_scores = exact_rule_score(rule, {n: groups[n] for n in widths})
    work = {'optimizer_steps': len(MANIFEST['seeds'])*MANIFEST['epochs'],
            'training_state_forward_and_backward_evaluations': len(train_states)*len(MANIFEST['seeds'])*MANIFEST['epochs'],
            'training_token_forward_and_backward_evaluations': sum(n*len(encoded[n][0]) for n in MANIFEST['training_widths'])*len(MANIFEST['seeds'])*MANIFEST['epochs'],
            'checkpoint_validation_state_evaluations': sum(len(encoded[n][0]) for n in MANIFEST['validation_widths'])*len(MANIFEST['seeds'])*MANIFEST['epochs'],
            'encoded_token_feature_values': sum(encoded[n][0].numel() for n in widths),
            'selected_test_state_evaluations': sum(len(encoded[n][0]) for n in MANIFEST['test_widths']),
            'distillation_training_rows': len(train_states),
            'distilled_exact_transition_checks': sum(len(encoded[n][0]) for n in widths),
            'elapsed_training_and_scoring_seconds_before_final_test': time.monotonic()-started,
            'scope': 'principal model/data operations, not a full floating-point instruction count; final per-seed train/validation scores and distillation predictions are additional'}
    return {'manifest': MANIFEST, 'dataset': dataset_record, 'seeds': histories,
            'learning_work': work,
            'selected_seed': seed, 'selected_epoch': epoch,
            'selected_test': score(model, encoded, MANIFEST['test_widths']),
            'model_parameters': sum(v.numel() for v in model.parameters()),
            'selected_model_state': {k: v.tolist() for k, v in model.state_dict().items()},
            'distilled_rule': {'threshold_from_training': threshold,
                               'text': export_text(rule, feature_names=FEATURE_NAMES, decimals=6),
                               'exact_scores': exact_scores,
                               'training_agreement': float(np.mean(rule.predict([rule_features(s) for s in train_states]) == (train_scores >= threshold)))},
            'versions': {'numpy': np.__version__, 'torch': torch.__version__, 'sklearn': sklearn.__version__},
            'limitations': ['finite neural fit, not exhaustive invariant search',
                            'complete-cycle labels require full small-domain enumeration',
                            'low variation is not exact conservation',
                            'no jump law, long-wait shortcut, or counting complexity bound follows']}


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument('output')
    args = parser.parse_args()
    groups, record = dataset()
    result = train(groups, record)
    Path(args.output).write_text(json.dumps(result, indent=2)+'\n')
