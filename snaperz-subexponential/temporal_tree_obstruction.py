"""Exact temporal tree blind-spot certificates lifted through sixteen-cell blocks."""

from collections import defaultdict

from hierarchical_mass_filters import features, interval_tree
from pair_marginal_obstruction import initial_history
from temporal_triple_obstruction import certificate as quiet_certificate


def certificates():
    base = quiet_certificate()
    quiet = base['quiet_cycle']
    history = initial_history(16, 178)
    tree = interval_tree(16)
    cases = ((0, 13), (1, 13), (2, 13), (2, 11),
             (3, 7), (3, 6), (4, 6), (4, 4), (5, 2))
    records = []
    for boundary, horizon in cases:
        canonical_features = [features(x, tree, boundary) for x in history]
        quiet_features = [features(x, tree, boundary) for x in quiet]
        lookups = []
        for index in range(len(tree)):
            lookup = {}
            for phase in range(horizon, 179):
                word = tuple(canonical_features[phase-t][index] for t in range(horizon+1))
                lookup.setdefault(word, phase)
            lookups.append(lookup)
        seeds = [j for j in range(34) if all(
            tuple(quiet_features[(j-t)%34][i] for t in range(horizon+1)) in lookup
            for i, lookup in enumerate(lookups))]
        assert seeds
        seed = seeds[0]
        matches = [lookup[tuple(quiet_features[(seed-t)%34][i] for t in range(horizon+1))]
                   for i, lookup in enumerate(lookups)]
        groups = defaultdict(list)
        for j in range(34):
            word = tuple((quiet[(j-t)%34][:boundary],
                          quiet[(j-t)%34][-boundary:] if boundary else ())
                         for t in range(horizon+1))
            groups[word].append(j)
        group = max(groups.values(), key=len)
        records.append({'boundary': boundary, 'horizon': horizon, 'seed_phase': seed,
                        'all_matching_seed_phases': seeds, 'node_match_phases': matches,
                        'common_boundary_history_phases': group,
                        'independent_choices_per_block': len(group)})
    return {'base_width': 16, 'quiet_period': 34, 'canonical_prefix_horizon': 178,
            'quiet_cycle': quiet, 'cases': records,
            'certificate_sweeps': 390, 'certificate_gate_evaluations': 390*15,
            'scope': ['balanced sixteen-cell subtrees joined by any ordered outer tree',
                      'joint inverse histories, including both child masses and boundary words',
                      'any matching seed disproves exact canonical representability at width 16q',
                      'invariant represented domains contain |G|^q independent quiet products',
                      'all witnesses are nonerodible; larger parameter choices remain open']}
