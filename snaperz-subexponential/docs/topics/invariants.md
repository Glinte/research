# Membership tests, invariants and filters

[All topics](README.md) · [Guide](../README.md) · [Current results](../../counting-results.md)

## [Canonical membership can support counting without phase coordinates](../../canonical-membership-counting.md)

- Code · [`aggregate.py`](../../aggregate.py), [`canonical_membership.py`](../../canonical_membership.py), [`static_orbit_counts.py`](../../static_orbit_counts.py)
- Tests · [`test_aggregate.py`](../../test_aggregate.py), [`test_canonical_membership.py`](../../test_canonical_membership.py), [`test_static_orbit_counts.py`](../../test_static_orbit_counts.py)
- Audit · [`canonical_membership_audit.py`](../../canonical_membership_audit.py)
- Data · [`canonical-membership-counting.json`](../../results/canonical-membership-counting.json)

## [Algebraic synthesis of a countable canonical membership predicate](../../algebraic-membership-synthesis.md)

- Code · [`algebraic_membership.py`](../../algebraic_membership.py), [`countable_membership.py`](../../countable_membership.py)
- Tests · [`test_algebraic_membership.py`](../../test_algebraic_membership.py), [`test_countable_membership.py`](../../test_countable_membership.py)
- Audit · [`algebraic_membership_audit.py`](../../algebraic_membership_audit.py)
- Data · [`algebraic-membership-synthesis.json`](../../results/algebraic-membership-synthesis.json)

## [Membership learning with exact counting and invariance checks](../../countable-membership-learning.md)

- Code · [`countable_membership.py`](../../countable_membership.py), [`membership_tree_learning.py`](../../membership_tree_learning.py)
- Tests · [`test_countable_membership.py`](../../test_countable_membership.py)
- Data · [`membership-tree-learning.json`](../../results/membership-tree-learning.json)

## [Exact invariant scores permit quadratic synthesis and squared readouts](../../invariant-score-counting.md)

- Code · [`invariant_score_counter.py`](../../invariant_score_counter.py)
- Tests · [`test_algebraic_membership.py`](../../test_algebraic_membership.py), [`test_amplified_potential.py`](../../test_amplified_potential.py), [`test_approximate_potential.py`](../../test_approximate_potential.py), [`test_invariant_score_counter.py`](../../test_invariant_score_counter.py), [`test_potential_counter.py`](../../test_potential_counter.py)
- Audit · [`invariant_score_audit.py`](../../invariant_score_audit.py)
- Data · [`invariant-score-counting.json`](../../results/invariant-score-counting.json)

## [Fixed global error budgets suffice for certified canonical counting](../../robust-root-isolation.md)

- Code · [`robust_root_isolation.py`](../../robust_root_isolation.py), [`robust_root_synthesis.py`](../../robust_root_synthesis.py)
- Tests · [`test_algebraic_membership.py`](../../test_algebraic_membership.py), [`test_amplified_potential.py`](../../test_amplified_potential.py), [`test_approximate_potential.py`](../../test_approximate_potential.py), [`test_potential_counter.py`](../../test_potential_counter.py), [`test_robust_root_isolation.py`](../../test_robust_root_isolation.py)
- Audit · [`robust_root_audit.py`](../../robust_root_audit.py)
- Data · [`robust-root-isolation.json`](../../results/robust-root-isolation.json)

## [Exact cubic discovery recovers the known tower restriction](../../cubic-boolean-invariants.md)

- Code · [`cubic_boolean_invariants.py`](../../cubic_boolean_invariants.py)
- Tests · [`test_cubic_boolean_invariants.py`](../../test_cubic_boolean_invariants.py)
- Data · [`cubic-boolean-invariants.json`](../../results/cubic-boolean-invariants.json)

## [A canonical test of single-floor modular trajectory charts](../../modular-clock-obstruction.md)

- Tests · [`test_modular_clock.py`](../../test_modular_clock.py)
- Audit · [`modular_clock_audit.py`](../../modular_clock_audit.py)
- Data · [`modular-clock-obstruction.json`](../../results/modular-clock-obstruction.json)

## [What determinant cancellation does and does not buy](../../modular-determinant-readout.md)

- Code · [`modular_determinant_readout.py`](../../modular_determinant_readout.py)
- Tests · [`test_modular_determinant_readout.py`](../../test_modular_determinant_readout.py)
- Audit · [`modular_determinant_audit.py`](../../modular_determinant_audit.py)
- Data · [`modular-determinant-readout.json`](../../results/modular-determinant-readout.json)

## [Additive prefix invariants over arbitrary abelian groups](../../modular-invariant-obstruction.md)

- Code · [`modular_invariant_obstruction.py`](../../modular_invariant_obstruction.py)
- Tests · [`test_modular_invariant_obstruction.py`](../../test_modular_invariant_obstruction.py)
- Data · [`modular-invariant-obstruction.json`](../../results/modular-invariant-obstruction.json)

## [Exact global filters for a small number of modular pulses](../../modular-pulse-filters.md)

- Code · [`modular_lap_certificates.py`](../../modular_lap_certificates.py), [`modular_pulse_filters.py`](../../modular_pulse_filters.py)
- Tests · [`test_modular_lap_certificates.py`](../../test_modular_lap_certificates.py), [`test_modular_pulse_filters.py`](../../test_modular_pulse_filters.py)
- Audit · [`flow_grammar_audit.py`](../../flow_grammar_audit.py), [`modular_lap_audit.py`](../../modular_lap_audit.py)
- Data · [`modular-lap-certificates.json`](../../results/modular-lap-certificates.json)

## [Ordered products: exact invariance is rigid, spectral invariance remains open](../../ordered-product-invariants.md)

- Code · [`ordered_product_invariants.py`](../../ordered_product_invariants.py)
- Tests · [`test_ordered_product_invariants.py`](../../test_ordered_product_invariants.py)
- Data · [`ordered-product-invariants.json`](../../results/ordered-product-invariants.json)

## [Hierarchical mass filters: an exact constructor and an infinite blind spot](../../hierarchical-mass-filters.md)

- Code · [`hierarchical_filter_obstruction.py`](../../hierarchical_filter_obstruction.py), [`hierarchical_mass_filters.py`](../../hierarchical_mass_filters.py)
- Tests · [`test_hierarchical_filter_obstruction.py`](../../test_hierarchical_filter_obstruction.py), [`test_hierarchical_mass_filters.py`](../../test_hierarchical_mass_filters.py)
- Audit · [`hierarchical_filter_audit.py`](../../hierarchical_filter_audit.py)
- Data · [`hierarchical-mass-filters.json`](../../results/hierarchical-mass-filters.json)

## [Total mass improves the sufficient filter parameters to o(n)](../../mass-bounded-filter-complexity.md)

- Code · [`mass_window_words.py`](../../mass_window_words.py), [`window_support_closure.py`](../../window_support_closure.py)

## [A root-seeded constructor for distant-coordinate filters with small tree bags](../../sparse-scope-filters.md)

- Code · [`sparse_rejection.py`](../../sparse_rejection.py), [`sparse_scope_filters.py`](../../sparse_scope_filters.py)
- Tests · [`test_sparse_rejection.py`](../../test_sparse_rejection.py), [`test_sparse_scope_filters.py`](../../test_sparse_scope_filters.py)
- Audit · [`sparse_scope_audit.py`](../../sparse_scope_audit.py)
- Data · [`sparse-scope-filters.json`](../../results/sparse-scope-filters.json)

## [Eternal survivors of weak filters, and the exact escape-horizon criterion](../../temporal-filter-survival.md)

- Code · [`temporal_triple_obstruction.py`](../../temporal_triple_obstruction.py), [`window_survival.py`](../../window_survival.py)
- Tests · [`test_lax_filter_cascade.py`](../../test_lax_filter_cascade.py), [`test_temporal_triple_obstruction.py`](../../test_temporal_triple_obstruction.py), [`test_temporal_window_filters.py`](../../test_temporal_window_filters.py), [`test_window_survival.py`](../../test_window_survival.py)
- Audit · [`temporal_survival_audit.py`](../../temporal_survival_audit.py)
- Data · [`temporal-filter-survival.json`](../../results/temporal-filter-survival.json)

## [Exact root-return transfers require orbit-scale temporal dimension](../../temporal-transfer-obstruction.md)

- Tests · [`test_temporal_transfer.py`](../../test_temporal_transfer.py)
- Audit · [`temporal_transfer_audit.py`](../../temporal_transfer_audit.py)
- Data · [`temporal-transfer-obstruction.json`](../../results/temporal-transfer-obstruction.json)

## [Temporal filter construction has an additive light-cone cost](../../temporal-tree-filters.md)

- Code · [`temporal_tree_filters.py`](../../temporal_tree_filters.py), [`temporal_tree_obstruction.py`](../../temporal_tree_obstruction.py), [`window_cone_compilation.py`](../../window_cone_compilation.py)
- Tests · [`test_temporal_tree_filters.py`](../../test_temporal_tree_filters.py), [`test_temporal_tree_obstruction.py`](../../test_temporal_tree_obstruction.py), [`test_window_cone_compilation.py`](../../test_window_cone_compilation.py)
- Audit · [`temporal_tree_audit.py`](../../temporal_tree_audit.py)
- Data · [`temporal-tree-filters.json`](../../results/temporal-tree-filters.json)

## [Weak filters, shared false positives, and short-time intersections](../../lax-filter-cascades.md)

- Code · [`lax_filter_cascade.py`](../../lax_filter_cascade.py), [`temporal_window_filters.py`](../../temporal_window_filters.py)
- Tests · [`test_lax_filter_cascade.py`](../../test_lax_filter_cascade.py), [`test_temporal_window_filters.py`](../../test_temporal_window_filters.py), [`test_window_support_closure.py`](../../test_window_support_closure.py)
- Audit · [`lax_filter_audit.py`](../../lax_filter_audit.py), [`temporal_filter_audit.py`](../../temporal_filter_audit.py)
- Data · [`lax-filter-cascade.json`](../../results/lax-filter-cascade.json), [`temporal-filter-closure.json`](../../results/temporal-filter-closure.json)

## [False positives trade representation size for survivor work](../../relaxed-power-filter-tradeoff.md)

- Code · [`relaxed_power_filters.py`](../../relaxed_power_filters.py)
- Tests · [`test_relaxed_power_filters.py`](../../test_relaxed_power_filters.py)
- Data · [`relaxed-power-filter-tradeoff.json`](../../results/relaxed-power-filter-tradeoff.json)

## [Exponential unordered-summary collisions inside the joint promise](../../joint-counter-collisions.md)

- Code · [`joint_counter_collisions.py`](../../joint_counter_collisions.py)
- Tests · [`test_balanced_block_filters.py`](../../test_balanced_block_filters.py), [`test_canonical_anchor_filters.py`](../../test_canonical_anchor_filters.py), [`test_erodible_block_filters.py`](../../test_erodible_block_filters.py), [`test_fixed_width_reversible.py`](../../test_fixed_width_reversible.py), [`test_invariant_score_counter.py`](../../test_invariant_score_counter.py), [`test_invertible_score_obstruction.py`](../../test_invertible_score_obstruction.py), [`test_joint_counter_collisions.py`](../../test_joint_counter_collisions.py), [`test_joint_sector_filters.py`](../../test_joint_sector_filters.py)
- Audit · [`joint_counter_collision_audit.py`](../../joint_counter_collision_audit.py)
- Data · [`joint-counter-collisions.json`](../../results/joint-counter-collisions.json)

## [Shared exact sweep and return factors must retain every state](../../joint-factor-obstruction.md)

- Code · [`joint_factor_obstruction.py`](../../joint_factor_obstruction.py)
- Tests · [`test_joint_factor_obstruction.py`](../../test_joint_factor_obstruction.py)
- Audit · [`joint_factor_audit.py`](../../joint_factor_audit.py)
- Data · [`joint-factor-obstruction.json`](../../results/joint-factor-obstruction.json)

## [Exponentially many survivors inside the full erodible-sector promise](../../joint-sector-filter-obstruction.md)

- Code · [`joint_sector_filters.py`](../../joint_sector_filters.py)
- Audit · [`joint_sector_filter_audit.py`](../../joint_sector_filter_audit.py)
- Data · [`joint-sector-filter-obstruction.json`](../../results/joint-sector-filter-obstruction.json)

## [Canonical collisions for commutative counters on the sector automaton](../../sector-counter-collisions.md)

- Code · [`sector_counter_collisions.py`](../../sector_counter_collisions.py)
- Tests · [`test_balanced_block_filters.py`](../../test_balanced_block_filters.py), [`test_canonical_anchor_filters.py`](../../test_canonical_anchor_filters.py), [`test_erodible_block_filters.py`](../../test_erodible_block_filters.py), [`test_fixed_width_reversible.py`](../../test_fixed_width_reversible.py), [`test_invariant_score_counter.py`](../../test_invariant_score_counter.py), [`test_invertible_score_obstruction.py`](../../test_invertible_score_obstruction.py), [`test_joint_sector_filters.py`](../../test_joint_sector_filters.py), [`test_sector_counter_collisions.py`](../../test_sector_counter_collisions.py)
- Audit · [`sector_counter_collision_audit.py`](../../sector_counter_collision_audit.py)
- Data · [`sector-counter-collisions.json`](../../results/sector-counter-collisions.json)

## [Additive counters cannot refine the sector invariant](../../sector-counter-obstruction.md)

- Code · [`sector_counter_obstruction.py`](../../sector_counter_obstruction.py)
- Tests · [`test_balanced_block_filters.py`](../../test_balanced_block_filters.py), [`test_canonical_anchor_filters.py`](../../test_canonical_anchor_filters.py), [`test_erodible_block_filters.py`](../../test_erodible_block_filters.py), [`test_fixed_width_reversible.py`](../../test_fixed_width_reversible.py), [`test_invariant_score_counter.py`](../../test_invariant_score_counter.py), [`test_invertible_score_obstruction.py`](../../test_invertible_score_obstruction.py), [`test_joint_sector_filters.py`](../../test_joint_sector_filters.py), [`test_sector_counter_obstruction.py`](../../test_sector_counter_obstruction.py)
- Audit · [`sector_counter_audit.py`](../../sector_counter_audit.py)
- Data · [`sector-counter-obstruction.json`](../../results/sector-counter-obstruction.json)

## [All-width and eventual invariant readouts of a supplied DFA](../../uniform-dfa-invariants.md)

- Code · [`uniform_dfa_invariants.py`](../../uniform_dfa_invariants.py)
- Tests · [`test_balanced_block_filters.py`](../../test_balanced_block_filters.py), [`test_canonical_anchor_filters.py`](../../test_canonical_anchor_filters.py), [`test_erodible_block_filters.py`](../../test_erodible_block_filters.py), [`test_fixed_width_reversible.py`](../../test_fixed_width_reversible.py), [`test_invariant_score_counter.py`](../../test_invariant_score_counter.py), [`test_invertible_score_obstruction.py`](../../test_invertible_score_obstruction.py), [`test_joint_sector_filters.py`](../../test_joint_sector_filters.py), [`test_uniform_dfa_invariants.py`](../../test_uniform_dfa_invariants.py)
- Audit · [`uniform_dfa_invariant_audit.py`](../../uniform_dfa_invariant_audit.py)
- Data · [`uniform-dfa-invariants.json`](../../results/uniform-dfa-invariants.json)

## [Phase-free recursive invariants collapse on the Catalan domain](../../recursive-invariant-obstruction.md)

- Code · [`recursive_invariant_obstruction.py`](../../recursive_invariant_obstruction.py)
- Tests · [`test_recursive_invariant_obstruction.py`](../../test_recursive_invariant_obstruction.py)
- Audit · [`recursive_invariant_audit.py`](../../recursive_invariant_audit.py)
- Data · [`recursive-invariant-obstruction.json`](../../results/recursive-invariant-obstruction.json)

## [Robust membership scores need extensive interactions or global features](../../local-score-obstruction.md)

- Code · [`local_score_obstruction.py`](../../local_score_obstruction.py)
- Tests · [`test_algebraic_membership.py`](../../test_algebraic_membership.py), [`test_amplified_potential.py`](../../test_amplified_potential.py), [`test_approximate_potential.py`](../../test_approximate_potential.py), [`test_local_score_obstruction.py`](../../test_local_score_obstruction.py), [`test_potential_counter.py`](../../test_potential_counter.py)
- Audit · [`local_score_audit.py`](../../local_score_audit.py)
- Data · [`local-score-obstruction.json`](../../results/local-score-obstruction.json)

## [Synthesize modular clocks one binary position at a time](../../residue-program.md)

- Code · [`residue_program.py`](../../residue_program.py)
- Tests · [`test_residue_program.py`](../../test_residue_program.py)

## [Missing recombinations force connections in every exact scope graph](../../scope-recombination.md)

- Code · [`scope_recombination.py`](../../scope_recombination.py)
- Tests · [`test_scope_recombination.py`](../../test_scope_recombination.py)
- Audit · [`scope_recombination_audit.py`](../../scope_recombination_audit.py)
- Data · [`scope-recombination.json`](../../results/scope-recombination.json)
