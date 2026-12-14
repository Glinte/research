# Packed periods and recursive rank cuts

[All topics](README.md) · [Guide](../README.md) · [Current results](../../counting-results.md)

## [Constructing a lap from the complexity of individual site histories](../../local-history.md)

- Code · [`local_history.py`](../../local_history.py), [`local_history_words.py`](../../local_history_words.py)
- Tests · [`test_local_history.py`](../../test_local_history.py), [`test_local_history_words.py`](../../test_local_history_words.py)

## [Removing ticks with three occupied sites](../../idle-history.md)

- Code · [`idle_edges.py`](../../idle_edges.py), [`idle_history.py`](../../idle_history.py), [`local_history_words.py`](../../local_history_words.py)
- Tests · [`test_idle_edges.py`](../../test_idle_edges.py), [`test_idle_history.py`](../../test_idle_history.py)

## [Adding three compressed histories](../../additive-history.md)

- Code · [`additive_history.py`](../../additive_history.py), [`local_history_words.py`](../../local_history_words.py)
- Tests · [`test_additive_history.py`](../../test_additive_history.py)

## [Reusing the result of an addition in a later equation](../../additive-layers.md)

## [A final addition with coefficients chosen after alignment](../../additive-conditional.md)

## [Learning a lap by linear combinations on the time digits](../../time-tensor.md)

- Code · [`time_tensor.py`](../../time_tensor.py), [`time_tensor_measure.cpp`](../../time_tensor_measure.cpp)
- Tests · [`test_time_tensor.py`](../../test_time_tensor.py)

## [Discovering the phase of a state from its possible endings](../../phase-rows.md)

- Code · [`phase_layout.py`](../../phase_layout.py), [`phase_measure.cpp`](../../phase_measure.cpp), [`phase_rows.py`](../../phase_rows.py), [`phase_trees.py`](../../phase_trees.py)
- Tests · [`test_phase_layout.py`](../../test_phase_layout.py), [`test_phase_measure.py`](../../test_phase_measure.py), [`test_phase_rows.py`](../../test_phase_rows.py), [`test_phase_trees.py`](../../test_phase_trees.py)

## [Learning visit times by ranks of monomial matrices](../../phase-series.md)

- Code · [`phase_measure.cpp`](../../phase_measure.cpp), [`phase_minors.py`](../../phase_minors.py), [`phase_series.py`](../../phase_series.py)
- Tests · [`test_phase_minors.py`](../../test_phase_minors.py), [`test_phase_series.py`](../../test_phase_series.py)

## [Recovering a full lap from individual site periods](../../site-periods.md)

- Code · [`local_history_words.py`](../../local_history_words.py), [`site_periods.py`](../../site_periods.py)
- Tests · [`test_site_periods.py`](../../test_site_periods.py)

## [Counting with independent clocks at every pile height](../../level-history.md)

- Code · [`level_history.py`](../../level_history.py), [`level_history_split.py`](../../level_history_split.py)
- Tests · [`test_level_history.py`](../../test_level_history.py)

## [Verifying a lap with three bits at each visited lattice point](../../path-history.md)

- Code · [`path_history.py`](../../path_history.py)
- Tests · [`test_path_history.py`](../../test_path_history.py)

## [Linear equations on directed reflection paths](../../path-potential.md)

- Code · [`path_potential.py`](../../path_potential.py)
- Tests · [`test_path_potential.py`](../../test_path_potential.py)

## [Locality limits for directed path potentials](../../path-locality.md)

- Code · [`path_locality.py`](../../path_locality.py)
- Tests · [`test_path_locality.py`](../../test_path_locality.py)
- Data · [`path-endpoints.csv`](../../results/path-endpoints.csv)

## [Counting from visits by one particle to one position](../../rank-history.md)

- Code · [`rank_history.py`](../../rank_history.py)
- Tests · [`test_rank_history.py`](../../test_rank_history.py), [`test_rank_path_transfer.py`](../../test_rank_path_transfer.py)

## [Reading rank excursions from single sites](../../rank-factor.md)

- Tests · [`test_rank_factor.py`](../../test_rank_factor.py), [`test_rank_path_transfer.py`](../../test_rank_path_transfer.py)

## [Exponentially many rank endpoints with subexponential site histories](../../local-history-feedback.md)

- Code · [`local_history_feedback.py`](../../local_history_feedback.py)
- Tests · [`test_local_history_feedback.py`](../../test_local_history_feedback.py)

## [Exact substring counts on the inverse lap](../../local-history-measure.md)

- Code · [`local_history_measure.cpp`](../../local_history_measure.cpp), [`local_history_measure.h`](../../local_history_measure.h)
- Tests · [`test_local_history_measure.py`](../../test_local_history_measure.py)

## [An exponential lap with short individual site histories](../../local-history-products.md)

## [Counting from separately copied small remainders](../../local-history-residues.md)

- Code · [`residue_history.py`](../../residue_history.py)
- Tests · [`test_residue_history.py`](../../test_residue_history.py)

## [Short site histories with superpolynomially many rank joins](../../local-history-seams.md)

- Code · [`local_history_seams.py`](../../local_history_seams.py)
- Tests · [`test_local_history_seams.py`](../../test_local_history_seams.py)

## [Polynomial site periods and exponentially many rank endpoints](../../local-history-spectrum.md)

- Code · [`local_history_spectrum.py`](../../local_history_spectrum.py)
- Tests · [`test_local_history_spectrum.py`](../../test_local_history_spectrum.py)

## [Exact counting in polynomial work per distinct contact endpoint](../../rank-merge.md)

- Code · [`rank_merge.py`](../../rank_merge.py), [`rank_merge_measure.cpp`](../../rank_merge_measure.cpp)
- Tests · [`test_rank_merge.py`](../../test_rank_merge.py)

## [Exact Snaperz counting and the remaining bounds](../../counting-results.md)

- Code · [`rank_charge_decode.py`](../../rank_charge_decode.py), [`scalar_counter.py`](../../scalar_counter.py), [`snaperz.py`](../../snaperz.py), [`support_pairs.py`](../../support_pairs.py), [`wall_totals.py`](../../wall_totals.py), [`wall_wait.py`](../../wall_wait.py)
- Tests · [`test_scalar_counter.py`](../../test_scalar_counter.py)
- Data · [`pulse-table.csv`](../../data/pulse-table.csv), [`pulses-12gt.csv`](../../data/pulses-12gt.csv)

## [A packed counter for the period, midpoint and pulse count](../../layer-clock.md)

- Code · [`layer_clock.cpp`](../../layer_clock.cpp), [`layer_row.h`](../../layer_row.h)
- Tests · [`test_layer_clock.py`](../../test_layer_clock.py)

## [One round per row of controlled swaps at even width](../../paired-layers.md)

- Code · [`paired_layers.py`](../../paired_layers.py)
- Tests · [`test_paired_layers.py`](../../test_paired_layers.py)

## [A tradeoff between orbit size and local history entropy](../../paired-critical.md)

- Tests · [`test_paired_critical.py`](../../test_paired_critical.py)

## [A numerical threshold for delayed attachments on packed laps](../../paired-launch.md)

- Code · [`paired_launch.py`](../../paired_launch.py)
- Tests · [`test_paired_launch.py`](../../test_paired_launch.py)

## [Many splits must support every early attachment](../../paired-launch-density.md)

- Code · [`paired_launch_density.py`](../../paired_launch_density.py)
- Tests · [`test_paired_launch_density.py`](../../test_paired_launch_density.py)

## [A fixed packed prefix supports every bounded attachment pattern](../../paired-launch-wave.md)

- Tests · [`test_paired_launch_wave.py`](../../test_paired_launch_wave.py)

## [Binary walks and changing the direction of prediction](../../paired-history.md)

- Code · [`paired_history.cpp`](../../paired_history.cpp)
- Tests · [`test_paired_history.py`](../../test_paired_history.py)

## [Counting even laps from two lists per walk](../../paired-arch.md)

- Code · [`paired_arch.py`](../../paired_arch.py)
- Tests · [`test_paired_arch.py`](../../test_paired_arch.py)

## [Counting even laps from rounded gaps](../../paired-gap.md)

- Code · [`paired-gap-check.py`](../../paired-gap-check.py), [`paired_gap.py`](../../paired_gap.py)
- Tests · [`test_paired_gap.py`](../../test_paired_gap.py)

## [A limit on linear checks of the individual gaps](../../paired-verify.md)

- Code · [`paired-verify-check.py`](../../paired-verify-check.py)

## [Counting with individual gaps and two-sided contexts](../../paired-verify-colors.md)

- Code · [`local_history_words.py`](../../local_history_words.py), [`paired-verify-census.py`](../../paired-verify-census.py), [`paired-verify-colors.py`](../../paired-verify-colors.py)

## [Verifying one-sided predictions by bounded drift](../../paired-factor-drift.md)

- Code · [`paired-factor-census.py`](../../paired-factor-census.py), [`paired-factor-drift.py`](../../paired-factor-drift.py), [`paired-verify-census.py`](../../paired-verify-census.py)

## [Counting even laps with separate target and control histories](../../paired-signal.md)

- Code · [`paired_signal.py`](../../paired_signal.py)
- Tests · [`test_paired_signal.py`](../../test_paired_signal.py)

## [The fastest boundary supply on the paired tape](../../paired-clamp.md)

- Code · [`paired_clamp.py`](../../paired_clamp.py)
- Tests · [`test_paired_clamp.py`](../../test_paired_clamp.py)

## [Extremal boundary bits on the binary tape](../../binary-clamp.md)

- Code · [`binary_clamp.py`](../../binary_clamp.py)
- Tests · [`test_binary_clamp.py`](../../test_binary_clamp.py)

## [Every proper clamped return is a smaller erasure clock](../../paired-erasure-bound.md)

- Tests · [`test_paired_erasure_bound.py`](../../test_paired_erasure_bound.py)

## [Reading all erasure events from a paired orbit](../../paired-exits.md)

- Code · [`controlled_peak.py`](../../controlled_peak.py), [`paired_exits.py`](../../paired_exits.py)
- Tests · [`test_paired_exits.py`](../../test_paired_exits.py)

## [Additive summaries of the paired tape at a single width](../../paired-autonomy.md)

- Tests · [`test_paired_autonomy.py`](../../test_paired_autonomy.py)

## [Position-dependent conservation laws see only insulated prefixes](../../paired-boundary.md)

## [A four-site binary rule for every width](../../parity-layers.md)

- Code · [`parity_layers.py`](../../parity_layers.py)
- Tests · [`test_parity_layers.py`](../../test_parity_layers.py)

## [Exact first visits and restart rows](../../event-clock.md)

- Code · [`event_clock.cpp`](../../event_clock.cpp), [`layer_row.h`](../../layer_row.h), [`wall_wait.py`](../../wall_wait.py)
- Tests · [`test_event_clock.py`](../../test_event_clock.py)
- Data · [`wall-wait-120.jsonl`](../../results/wall-wait-120.jsonl)

## [Recursive counting from contacts on the packed lap](../../rank-cover.md)

- Code · [`rank_cover.py`](../../rank_cover.py)
- Tests · [`test_rank_cover.py`](../../test_rank_cover.py)

## [One sequence of jumps per isolated interval](../../rank-cover-chains.md)

- Code · [`rank_cover_chains.cpp`](../../rank_cover_chains.cpp)
- Tests · [`test_rank_cover_chains.py`](../../test_rank_cover_chains.py)

## [A sharper coefficient for the rank cover bound](../../rank-cover-pruning.md)

- Tests · [`test_rank_cover_pruning.py`](../../test_rank_cover_pruning.py)

## [How long a large family of first covers must take](../../rank-cover-window.md)

- Tests · [`test_rank_cover_window.py`](../../test_rank_cover_window.py)

## [Choose the longest free interval over many ranks](../../rank-release-adaptive.md)

- Code · [`rank_release_adaptive.py`](../../rank_release_adaptive.py)
- Tests · [`test_rank_release_adaptive.py`](../../test_rank_release_adaptive.py)

## [Enumerating positive rise packets by two forward searches](../../rank-release-dual.md)

- Code · [`rank_release_dual.py`](../../rank_release_dual.py)
- Tests · [`test_rank_release_dual.py`](../../test_rank_release_dual.py)

## [Repeated covers of one isolated particle range](../../rank-release-images.md)

- Code · [`rank_release_images.py`](../../rank_release_images.py)
- Tests · [`test_rank_release_images.py`](../../test_rank_release_images.py)

## [Ordered contacts and coalescing markers](../../rank-release-order.md)

- Code · [`rank_release_order.py`](../../rank_release_order.py)
- Tests · [`test_rank_release_order.py`](../../test_rank_release_order.py)

## [A renewal bound for erasure with a time limit](../../rank-release-renewal.md)

- Tests · [`test_rank_release_renewal.py`](../../test_rank_release_renewal.py)

## [Slow crossings at most distinct rank cover endpoints](../../rank-release-speed.md)

- Tests · [`test_rank_release_speed.py`](../../test_rank_release_speed.py)

## [Counting even laps from the last particle and exceptional excursions](../../pruned-forest.md)

- Code · [`pruned_forest.py`](../../pruned_forest.py)
- Tests · [`test_pruned_forest.py`](../../test_pruned_forest.py)

## [Predicting a hidden excursion from either end of a peak](../../rank-fringes.md)

- Code · [`rank_fringes.py`](../../rank_fringes.py)
- Tests · [`test_rank_fringes.py`](../../test_rank_fringes.py)

## [Grouping ambiguous plateaus by one nearby particle](../../rank-anchors.md)

- Code · [`rank_anchors.py`](../../rank_anchors.py)
- Tests · [`test_rank_anchors.py`](../../test_rank_anchors.py)

## [Counting with one bit on a short peak](../../rank-peak-bits.md)

- Code · [`rank_peak_bits.py`](../../rank_peak_bits.py), [`rank_peak_census.py`](../../rank_peak_census.py)
- Tests · [`test_rank_peak_bits.py`](../../test_rank_peak_bits.py)

## [Looking past periodic stretches in the short peak test](../../rank-peak-context.md)

- Code · [`rank_peak_context.py`](../../rank_peak_context.py)
- Tests · [`test_rank_peak_context.py`](../../test_rank_peak_context.py)

## [An exact counter using only adjacent position histories](../../rank-separation.md)

- Code · [`rank_separation.py`](../../rank_separation.py)
- Tests · [`test_rank_separation.py`](../../test_rank_separation.py)

## [Checking two compressed masks against a common word](../../rank-alignment.md)

- Code · [`local_history_words.py`](../../local_history_words.py), [`rank_alignment.py`](../../rank_alignment.py)
- Tests · [`test_rank_alignment.py`](../../test_rank_alignment.py)

## [Measuring the least separation scale on a literal lap](../../rank-alignment-census.md)

- Code · [`rank_alignment_census.cpp`](../../rank_alignment_census.cpp)
- Tests · [`test_rank_alignment_census.py`](../../test_rank_alignment_census.py)

## [A six-step rank word forcing separation on the scale of a full lap](../../rank-alignment-orbits.md)

- Tests · [`test_rank_alignment_orbits.py`](../../test_rank_alignment_orbits.py)

## [Computing the forbidden shifts of two masks](../../rank-shifts.md)

- Code · [`local_history_words.py`](../../local_history_words.py), [`rank_shifts.py`](../../rank_shifts.py)
- Tests · [`test_rank_shifts.py`](../../test_rank_shifts.py)

## [A joint history from one locally periodic mask](../../rank-factor-runs.md)

## [Repetition on one side of a particle](../../rank-repeat.md)

- Code · [`rank_repeat.py`](../../rank_repeat.py)
- Tests · [`test_rank_repeat.py`](../../test_rank_repeat.py)

## [A split survives a straight descent and ascent](../../rank-periodic-valleys.md)

- Tests · [`rank_periodic_valleys_tests.py`](../../rank_periodic_valleys_tests.py)

## [The split language on a period-six stretch](../../rank-periodic-six.md)

- Tests · [`rank_periodic_six_tests.py`](../../rank_periodic_six_tests.py)

## [The true head restricts the blocked peaks of a six-step run](../../rank-periodic-left.md)

- Code · [`rank_periodic_left.cpp`](../../rank_periodic_left.cpp)
- Tests · [`rank_periodic_left_tests.py`](../../rank_periodic_left_tests.py)

## [Certifying one of two equalities on four compressed words](../../rank-alignment-four.md)

- Code · [`local_history_words.py`](../../local_history_words.py), [`rank_alignment_four.py`](../../rank_alignment_four.py)
- Tests · [`test_rank_alignment_four.py`](../../test_rank_alignment_four.py)

## [Counting with sparse disagreements between repeated collision histories](../../rank-ambiguity.md)

- Code · [`rank-ambiguity.cpp`](../../rank-ambiguity.cpp)

## [A density bound for positive births in both orientations](../../rank-birth-density.md)

- Code · [`rank_birth_density.py`](../../rank_birth_density.py)

## [Two comparisons of positive births at distant sites](../../rank-birth-differences.md)

- Tests · [`test_rank_birth_differences.py`](../../test_rank_birth_differences.py)

## [Erasing excursions of individual ranks](../../rank-birth-excursions.md)

- Code · [`rank_birth_excursions.py`](../../rank_birth_excursions.py)
- Tests · [`test_rank_birth_excursions.py`](../../test_rank_birth_excursions.py)

## [Positive births suffice on both sides of a strip](../../rank-birth-mixed.md)

- Tests · [`test_rank_birth_mixed.py`](../../test_rank_birth_mixed.py)

## [Recovering negative charges from positive episodes](../../rank-birth-positive.md)

- Code · [`rank_birth_positive.py`](../../rank_birth_positive.py)

## [Keeping only collisions beyond repayment](../../rank-birth-tail.md)

- Code · [`rank_birth_tail.py`](../../rank_birth_tail.py)
- Tests · [`test_rank_birth_tail.py`](../../test_rank_birth_tail.py)

## [Where the excess collisions at the next cut come from](../../rank-birth-weight.md)

- Code · [`rank_birth_weight.py`](../../rank_birth_weight.py)

## [XOR comparisons of the last collisions in a run](../../rank-birth-xor.md)

- Tests · [`test_rank_birth_xor.py`](../../test_rank_birth_xor.py)

## [Replaying from a neighboring block with few particles](../../rank-block-anchor.md)

- Tests · [`test_rank_block_anchor.py`](../../test_rank_block_anchor.py)

## [One ordinary total and one boundary suffice](../../rank-block-breaks.md)

- Tests · [`test_rank_block_breaks.py`](../../test_rank_block_breaks.py)

## [Many extension cycles in both directions on one open strip](../../rank-block-cycle-strip.md)

- Tests · [`test_rank_block_cycle_strip.py`](../../test_rank_block_cycle_strip.py)

## [An additive bound from the cycles of an extension graph](../../rank-block-cycles.md)

- Code · [`rank_block_cycles.py`](../../rank_block_cycles.py)
- Tests · [`test_rank_block_cycles.py`](../../test_rank_block_cycles.py)

## [Hard intervals at one length and the same starts](../../rank-block-frequency.md)

## [Reading both boundaries from three time delays](../../rank-block-grid.md)

- Tests · [`test_rank_block_grid.py`](../../test_rank_block_grid.py)

## [A different clock at each sampled cut](../../rank-block-grid-shifts.md)

- Tests · [`test_rank_block_grid_shifts.py`](../../test_rank_block_grid_shifts.py)

## [A typical interval mass suffices for exact counting](../../rank-block-mass.md)

- Code · [`rank_block_mass.cpp`](../../rank_block_mass.cpp)
- Tests · [`test_rank_block_mass.py`](../../test_rank_block_mass.py)

## [Two adjacent blocks read in opposite directions](../../rank-block-mixed.md)

- Tests · [`test_rank_block_mixed.py`](../../test_rank_block_mixed.py)

## [Counting from a chain of ordinary block totals](../../rank-block-paths.md)

- Tests · [`test_rank_block_paths.py`](../../test_rank_block_paths.py)

## [Replaying one interval from its mass and its reflection](../../rank-block-reflection.md)

- Tests · [`test_rank_block_reflection.py`](../../test_rank_block_reflection.py)

## [A whole band of ranks survives changes of timing](../../rank-block-rigidity.md)

- Code · [`rank_block_rigidity.py`](../../rank_block_rigidity.py)
- Tests · [`test_rank_block_rigidity.py`](../../test_rank_block_rigidity.py)

## [Departure runs and the first vacancy](../../rank-block-runs.md)

## [Four intervals across one site](../../rank-block-shifts.md)

- Tests · [`test_rank_block_shifts.py`](../../test_rank_block_shifts.py)

## [Simple visit gaps can hide all the interval readings beyond site 16](../../rank-block-snapshot-gaps.md)

- Tests · [`test_rank_block_snapshot_gaps.py`](../../test_rank_block_snapshot_gaps.py)

## [Average the interval scores at each cut before taking a local maximum](../../rank-block-snapshot-rows.md)

## [Counting from interval masses at sparse times](../../rank-block-snapshots.md)

- Code · [`rank_block_snapshots.cpp`](../../rank_block_snapshots.cpp), [`rank_block_snapshots.py`](../../rank_block_snapshots.py)
- Tests · [`test_rank_block_snapshot_scan.py`](../../test_rank_block_snapshot_scan.py), [`test_rank_block_snapshots.py`](../../test_rank_block_snapshots.py)

## [Distinct middle words force independent rows](../../rank-block-span.md)

## [A block with a simple total and a complicated reflected pair](../../rank-block-strip.md)

- Tests · [`test_rank_block_strip.py`](../../test_rank_block_strip.py)

## [A common band of separated charge patterns](../../rank-charge-bands.md)

## [Counting from differences between signed charges](../../rank-charge-differences.md)

- Code · [`rank_charge_decode.py`](../../rank_charge_decode.py)
- Tests · [`test_rank_charge_differences.py`](../../test_rank_charge_differences.py)

## [One stationary binary reading of short windows](../../rank-charge-hash.md)

- Tests · [`test_rank_charge_hash.py`](../../test_rank_charge_hash.py)

## [Exact charge counts at the first sixteen sites](../../rank-charge-head.md)

- Tests · [`test_rank_charge_head.py`](../../test_rank_charge_head.py)

## [A typical pair of signed charges suffices at all lengths](../../rank-charge-pairs.md)

- Tests · [`test_rank_charge_pairs.py`](../../test_rank_charge_pairs.py)

## [Long stretches require long individual charge periods](../../rank-charge-periods.md)

- Tests · [`test_rank_charge_periods.py`](../../test_rank_charge_periods.py)

## [A birth can reset the seven-cut prediction](../../rank-charge-reset.md)

- Tests · [`test_rank_charge_reset.py`](../../test_rank_charge_reset.py)

## [Site seventeen and replay from adjacent section rows](../../rank-charge-seventeen.md)

- Tests · [`test_rank_charge_seventeen.py`](../../test_rank_charge_seventeen.py)

## [Short and long cyclic charge scores](../../rank-charge-spectrum.md)

- Code · [`rank-charge-spectrum.cpp`](../../rank-charge-spectrum.cpp)
- Tests · [`test_rank_charge_spectrum.py`](../../test_rank_charge_spectrum.py)

## [Combining pair observations with cost per neighbor](../../rank-charge-star.md)

## [Two independent charge patterns can reach the same seven masks](../../rank-charge-strip.md)

- Tests · [`test_rank_charge_strip.py`](../../test_rank_charge_strip.py)

## [One arbitrary reversible comparison per pair of charges](../../rank-charge-sums.md)

- Tests · [`test_rank_charge_sums.py`](../../test_rank_charge_sums.py)

## [Two collision clocks for a strip with an arbitrary starting row](../../rank-clip-clock.md)

- Code · [`rank_clip_clock.py`](../../rank_clip_clock.py)
- Tests · [`test_rank_clip_clock.py`](../../test_rank_clip_clock.py)

## [Clipped counting from short spatial intervals of low height](../../rank-clip-columns.md)

- Tests · [`test_rank_clip_columns.py`](../../test_rank_clip_columns.py)

## [A burst of charges on a sublinear time scale](../../rank-clock-bursts.md)

- Code · [`rank-clock-bursts.py`](../../rank-clock-bursts.py)

## [Seven charge histories determine the output](../../rank-clock-charges.md)

- Code · [`local_history_words.py`](../../local_history_words.py), [`rank_charge_decode.py`](../../rank_charge_decode.py)
- Tests · [`test_rank_charge_decode.py`](../../test_rank_charge_decode.py), [`test_rank_clock_charges.py`](../../test_rank_clock_charges.py)

## [A single large mask forces exchanges across whole strips](../../rank-clock-global.md)

- Code · [`rank-clock-global.py`](../../rank-clock-global.py)

## [Large collision ratios on an open prefix](../../rank-clock-head.md)

- Code · [`rank-clock-head.py`](../../rank-clock-head.py)

## [Two collision masks facing opposite directions](../../rank-clock-opposite.md)

- Code · [`rank-clock-opposite.py`](../../rank-clock-opposite.py)

## [Predicting the last cut from the start of a quiet interval](../../rank-clock-predict.md)

- Code · [`rank_clock_predict.py`](../../rank_clock_predict.py)
- Tests · [`test_rank_clock_predict.py`](../../test_rank_clock_predict.py)

## [Seven cuts with no change of adjusted mass](../../rank-clock-quiet.md)

- Code · [`rank-clock-quiet.py`](../../rank-clock-quiet.py)

## [A single interval needs a long chain of charged sites](../../rank-clock-return.md)

- Code · [`rank-clock-return.py`](../../rank-clock-return.py)

## [Disagreements moving outward on both collision clocks](../../rank-clock-waves.md)

- Code · [`rank-clock-waves.py`](../../rank-clock-waves.py)

## [A bounded delay from a small pile to a short occupied run](../../rank-column-delay.md)

- Code · [`rank-column-delay.py`](../../rank-column-delay.py)

## [Column restrictions near a prefix contact at even width](../../rank-column-even.md)

- Code · [`rank-column-even.py`](../../rank-column-even.py), [`rank-column-left-check.py`](../../rank-column-left-check.py)

## [What the two incident fluxes tell us separately](../../rank-column-flux.md)

- Code · [`rank-column-flux.py`](../../rank-column-flux.py)

## [Exact lengths of empty runs ending at height zero](../../rank-column-gaps.md)

- Code · [`rank-column-gaps.py`](../../rank-column-gaps.py)

## [Predicting an empty gap from the row at its first drop](../../rank-column-launch.md)

- Code · [`rank-column-launch.py`](../../rank-column-launch.py)

## [Independent phases through eleven neighboring columns](../../rank-column-left.md)

- Code · [`rank-column-left-check.py`](../../rank-column-left-check.py)

## [A uniform bound on completion images and exact erasure times](../../rank-completion-pruning.md)

- Tests · [`test_rank_completion_pruning.py`](../../test_rank_completion_pruning.py)

## [A single-cycle scan with an initial interval for every terminal suffix](../../rank-contour.md)

- Code · [`rank_contour.py`](../../rank_contour.py)
- Tests · [`test_rank_contour.py`](../../test_rank_contour.py)

## [A local bound on how much mass can cross a cut](../../rank-current-window.md)

- Tests · [`test_rank_current_window.py`](../../test_rank_current_window.py)

## [Distinct rows at both signs of a legal delay](../../rank-delay-forcing.md)

- Code · [`rank-delay-forcing.py`](../../rank-delay-forcing.py)

## [Paying only for new substrings that resist an arithmetic check](../../rank-disjoint.md)

- Code · [`local_history_words.py`](../../local_history_words.py), [`rank_disjoint.py`](../../rank_disjoint.py), [`rank_progressions.py`](../../rank_progressions.py), [`rank_relation.py`](../../rank_relation.py)
- Tests · [`test_rank_disjoint.py`](../../test_rank_disjoint.py), [`test_rank_relation.py`](../../test_rank_relation.py)

## [Legal delays that all resist the arithmetic test](../../rank-disjoint-offset.md)

## [Three charges at each end of the packed lap](../../rank-duration-charges.md)

- Code · [`rank-duration-charges.py`](../../rank-duration-charges.py)
- Tests · [`test_rank_duration_charges.py`](../../test_rank_duration_charges.py)

## [Grouping erasure waits at comparable scales](../../rank-erasure-scales.md)

- Tests · [`test_rank_erasure_scales.py`](../../test_rank_erasure_scales.py)

## [Summing gains from gaps of different sizes](../../rank-erasure-weights.md)

- Tests · [`test_rank_erasure_weights.py`](../../test_rank_erasure_weights.py)

## [Propagating factor bounds from the head](../../rank-factor-transfer.md)

- Code · [`rank_factor_transfer.cpp`](../../rank_factor_transfer.cpp)
- Tests · [`rank_factor_transfer_tests.py`](../../rank_factor_transfer_tests.py)

## [One marked edge per site suffices at every width](../../rank-flux-blocks.md)

- Code · [`rank-flux-blocks.py`](../../rank-flux-blocks.py)

## [Predicting without the initial right support at most first hits](../../rank-flux-erasure.md)

- Code · [`rank-flux-erasure-strips.py`](../../rank-flux-erasure-strips.py), [`rank-flux-erasure.py`](../../rank-flux-erasure.py)

## [Separating a wait list from the first-hit history](../../rank-flux-erasure-split.md)

- Code · [`rank-flux-erasure-split.py`](../../rank-flux-erasure-split.py)

## [Paying for a discharge flag only where both readings vary](../../rank-flux-multi.md)

- Code · [`rank-flux-multi.py`](../../rank-flux-multi.py), [`rank_flux_multi.py`](../../rank_flux_multi.py)
- Tests · [`test_rank_flux_multi.py`](../../test_rank_flux_multi.py)

## [Three separations between sufficient bounds](../../rank-flux-separation.md)

- Code · [`rank-flux-separation.py`](../../rank-flux-separation.py)

## [Erasing sole-discharge labels on longer collision runs](../../rank-flux-sole.md)

- Code · [`rank-flux-sole.py`](../../rank-flux-sole.py)

## [Erasing all silent wait labels](../../rank-flux-tokens.md)

- Code · [`rank-flux-tokens.py`](../../rank-flux-tokens.py)

## [Visible episodes at every width](../../rank-flux-visible.md)

- Code · [`rank-flux-check.py`](../../rank-flux-check.py)

## [Putting the silent wait mark on the first collision](../../rank-flux-waits.md)

- Code · [`rank-flux-waits.py`](../../rank-flux-waits.py)

## [Bounding histories from a cut in either direction](../../rank-follower.md)

- Code · [`rank_follower.py`](../../rank_follower.py), [`rank_follower_census.py`](../../rank_follower_census.py)
- Tests · [`rank_follower_tests.py`](../../rank_follower_tests.py)

## [Two straight valleys separated by arbitrary motion](../../rank-follower-bridge.md)

- Tests · [`rank_follower_bridge_tests.py`](../../rank_follower_bridge_tests.py)

## [One split bit on a chain of peaks at different heights](../../rank-follower-chain.md)

- Tests · [`rank_follower_chain_tests.py`](../../rank_follower_chain_tests.py)

## [How many split bits do mixed bottom durations require?](../../rank-follower-mixed.md)

- Tests · [`rank_follower_mixed_tests.py`](../../rank_follower_mixed_tests.py)

## [A descent fixes a suffix of the row and its next splits](../../rank-follower-reset.md)

- Code · [`rank_follower_reset.py`](../../rank_follower_reset.py)
- Tests · [`rank_follower_reset_tests.py`](../../rank_follower_reset_tests.py)

## [Reading a site's missing support from collisions on its left](../../rank-gain.md)

- Code · [`rank-gain-check.py`](../../rank-gain-check.py)

## [Paying once per band of particle counts](../../rank-gap-bands.md)

- Code · [`rank_merge_measure.cpp`](../../rank_merge_measure.cpp)
- Tests · [`rank_gap_band_tests.py`](../../rank_gap_band_tests.py)

## [Arbitrary phase choices along a chain of long nested gaps](../../rank-gap-branch.md)

- Code · [`rank_gap_branch.py`](../../rank_gap_branch.py)
- Tests · [`rank_gap_branch_tests.py`](../../rank_gap_branch_tests.py)

## [A subpower loss in the exponential rate for finite rank covers](../../rank-gap-capacity.md)

- Code · [`rank_gap_capacity.py`](../../rank_gap_capacity.py)
- Tests · [`rank_gap_capacity_tests.py`](../../rank_gap_capacity_tests.py)

## [Independent local choices at first coverage](../../rank-gap-density.md)

- Code · [`rank_gap_density.py`](../../rank_gap_density.py)
- Tests · [`rank_gap_density_tests.py`](../../rank_gap_density_tests.py)

## [How long a branch can keep most of its duration](../../rank-gap-depth.md)

- Code · [`rank_gap_depth.py`](../../rank_gap_depth.py)
- Tests · [`rank_gap_depth_tests.py`](../../rank_gap_depth_tests.py)

## [One gap at a time suffices for rank counting](../../rank-gap-descent.md)

- Code · [`rank_merge_measure.cpp`](../../rank_merge_measure.cpp)
- Tests · [`rank_gap_descent_tests.py`](../../rank_gap_descent_tests.py)

## [Common boundary histories on one side of a closing contact](../../rank-gap-drive.md)

- Code · [`rank_gap_drive.py`](../../rank_gap_drive.py)
- Tests · [`rank_gap_drive_tests.py`](../../rank_gap_drive_tests.py)

## [Moving a first cover away from an edge](../../rank-gap-edge.md)

- Code · [`rank_gap_edge.py`](../../rank_gap_edge.py)
- Tests · [`rank_gap_edge_tests.py`](../../rank_gap_edge_tests.py)

## [Ignoring sampled cycles with short individual periods](../../rank-gap-escape.md)

- Code · [`rank_gap_escape.py`](../../rank_gap_escape.py)
- Tests · [`rank_gap_escape_tests.py`](../../rank_gap_escape_tests.py)

## [Repeated full covers or records at a free gap](../../rank-gap-excursion.md)

## [Ordered rank samples for the hidden pieces](../../rank-gap-exposure.md)

- Code · [`rank_gap_exposure.py`](../../rank_gap_exposure.py)
- Tests · [`rank_gap_exposure_tests.py`](../../rank_gap_exposure_tests.py)

## [A repeated pair with a varying exterior outside the packed orbit](../../rank-gap-exterior.md)

- Code · [`rank_gap_exterior.cpp`](../../rank_gap_exterior.cpp), [`rank_gap_exterior.py`](../../rank_gap_exterior.py)

## [Discovering the root graph by indexed jumps](../../rank-gap-extract.md)

- Code · [`rank_gap_extract.py`](../../rank_gap_extract.py)
- Tests · [`rank_gap_extract_tests.py`](../../rank_gap_extract_tests.py)

## [Repeating the prefix construction inside a finite piece](../../rank-gap-finite.md)

- Code · [`rank_gap_finite.py`](../../rank_gap_finite.py)
- Tests · [`rank_gap_finite_tests.py`](../../rank_gap_finite_tests.py)

## [A forest of first occurrences for the whole merge count](../../rank-gap-forest.md)

- Code · [`rank_gap_forest.py`](../../rank_gap_forest.py), [`rank_gap_profiles.py`](../../rank_gap_profiles.py)
- Tests · [`rank_gap_forest_tests.py`](../../rank_gap_forest_tests.py), [`rank_gap_profiles_tests.py`](../../rank_gap_profiles_tests.py)

## [Repeated forks on the packed lap](../../rank-gap-forks.md)

- Code · [`rank-gap-forks.cpp`](../../rank-gap-forks.cpp)

## [Widest letters on the reduced kernel permutation](../../rank-gap-kernel.md)

- Code · [`rank_gap_kernel.py`](../../rank_gap_kernel.py)
- Tests · [`rank_gap_kernel_tests.py`](../../rank_gap_kernel_tests.py)

## [Repeated prefixes of almost the full exponential size](../../rank-gap-ladder.md)

- Code · [`rank_gap_ladder.py`](../../rank_gap_ladder.py)
- Tests · [`rank_gap_ladder_tests.py`](../../rank_gap_ladder_tests.py)

## [A chronological grammar on the productive root events](../../rank-gap-leaves.md)

- Code · [`rank_gap_leaves.py`](../../rank_gap_leaves.py)
- Tests · [`rank_gap_leaves_tests.py`](../../rank_gap_leaves_tests.py)

## [Two branches per level from one programmable suffix](../../rank-gap-narrow.md)

- Code · [`rank_gap_narrow.py`](../../rank_gap_narrow.py)
- Tests · [`rank_gap_narrow_tests.py`](../../rank_gap_narrow_tests.py)

## [Two halves with their own site histories](../../rank-gap-novel.md)

- Code · [`rank_gap_novel.cpp`](../../rank_gap_novel.cpp)
- Tests · [`rank_gap_novel_tests.py`](../../rank_gap_novel_tests.py)

## [Two collision masks and a length on each positive run](../../rank-gap-odd.md)

- Code · [`rank-gap-odd-check.py`](../../rank-gap-odd-check.py)

## [Two gap observations of one particle gate](../../rank-gap-pairs.md)

- Code · [`rank_gap_pairs.py`](../../rank_gap_pairs.py)
- Tests · [`rank_gap_pairs_tests.py`](../../rank_gap_pairs_tests.py)

## [Bounding the short charge from sparse rank observations](../../rank-gap-peaks.md)

- Code · [`rank_gap_peaks.py`](../../rank_gap_peaks.py)
- Tests · [`rank_gap_peaks_tests.py`](../../rank_gap_peaks_tests.py)

## [Which first contacts carry new site words?](../../rank-gap-phrases.md)

- Code · [`rank_gap_phrases.py`](../../rank_gap_phrases.py)
- Tests · [`rank_gap_phrases_tests.py`](../../rank_gap_phrases_tests.py)

## [Independent choices inside one packed orbit](../../rank-gap-products.md)

- Code · [`rank_gap_products.cpp`](../../rank_gap_products.cpp), [`rank_gap_products.py`](../../rank_gap_products.py)
- Tests · [`rank_gap_products_tests.py`](../../rank_gap_products_tests.py), [`test_rank_gap_products_native.py`](../../test_rank_gap_products_native.py)

## [Constructing prefix covers with queries on single gap tails](../../rank-gap-queries.md)

- Code · [`rank_gap_queries.py`](../../rank_gap_queries.py)
- Tests · [`rank_gap_queries_tests.py`](../../rank_gap_queries_tests.py)

## [Renewing one rank at a time under a common head history](../../rank-gap-renew.md)

- Code · [`rank_gap_renew.py`](../../rank_gap_renew.py)
- Tests · [`rank_gap_renew_tests.py`](../../rank_gap_renew_tests.py)

## [Two empty successors and the retained gap test](../../rank-gap-return.md)

- Code · [`rank-gap-return.py`](../../rank-gap-return.py)

## [The packed period is a path count on the root alphabet](../../rank-gap-root.md)

- Code · [`rank_gap_root.py`](../../rank_gap_root.py)
- Tests · [`rank_gap_root_tests.py`](../../rank_gap_root_tests.py)

## [Hiding full events while exposing every proper row](../../rank-gap-sensors.md)

- Code · [`rank_gap_sensors.py`](../../rank_gap_sensors.py)
- Tests · [`rank_gap_sensors_tests.py`](../../rank_gap_sensors_tests.py)

## [Repeated gains inside a rectangle of fresh factors](../../rank-gap-signal.md)

- Tests · [`rank_gap_signal_tests.py`](../../rank_gap_signal_tests.py)

## [Discarding sampled blocks with simple site words](../../rank-gap-simple.md)

- Code · [`rank_gap_simple.py`](../../rank_gap_simple.py)
- Tests · [`rank_gap_simple_tests.py`](../../rank_gap_simple_tests.py)

## [Arbitrary binary gap checks on eleven columns](../../rank-gap-strip.md)

- Code · [`rank-gap-strip.py`](../../rank-gap-strip.py)

## [Large endpoint counts require every small isolated phase](../../rank-gap-tail.md)

- Code · [`rank_gap_tail.py`](../../rank_gap_tail.py)
- Tests · [`rank_gap_tail_tests.py`](../../rank_gap_tail_tests.py)

## [Only the hidden particles on the leaf intervals remain](../../rank-gap-tapes.md)

- Code · [`rank_gap_tapes.py`](../../rank_gap_tapes.py)
- Tests · [`rank_gap_tapes_tests.py`](../../rank_gap_tapes_tests.py)

## [How much of one gap is visible from its head?](../../rank-gap-visibility.md)

- Code · [`rank_gap_visibility.cpp`](../../rank_gap_visibility.cpp)
- Tests · [`rank_gap_visibility_tests.py`](../../rank_gap_visibility_tests.py)

## [What the widths of prefix marks can tell us](../../rank-gap-widths.md)

- Code · [`rank_gap_widths.py`](../../rank_gap_widths.py)
- Tests · [`rank_gap_widths_tests.py`](../../rank_gap_widths_tests.py)

## [One letter replays the surrounding prefix marks](../../rank-gap-word.md)

- Code · [`rank_gap_word.py`](../../rank_gap_word.py), [`rank_merge_measure.cpp`](../../rank_merge_measure.cpp)
- Tests · [`rank_gap_word_tests.py`](../../rank_gap_word_tests.py)

## [The individual particle moves form a median graph](../../rank-geometry.md)

- Code · [`rank_geometry.py`](../../rank_geometry.py)
- Tests · [`test_rank_geometry.py`](../../test_rank_geometry.py)

## [Two period-preserving orders generate the alternating or symmetric group](../../rank-group.md)

- Code · [`rank_group.py`](../../rank_group.py)
- Tests · [`test_rank_group.py`](../../test_rank_group.py)

## [Counting hits touching a right collision](../../rank-hit-counts.md)

- Code · [`rank-hit-counts.py`](../../rank-hit-counts.py)

## [A silent wait can hide the single-hit mark on ten open sites](../../rank-hit-counts-strip.md)

- Code · [`rank-hit-counts-strip.py`](../../rank-hit-counts-strip.py)

## [Separating the isolated waits from the transfers](../../rank-isolated.md)

- Code · [`rank-isolated-check.py`](../../rank-isolated-check.py)

## [Resolving transfer ambiguities except at the first gain in a block](../../rank-local-gains.md)

- Code · [`rank-local-gains.cpp`](../../rank-local-gains.cpp)

## [Two neighboring collision masks suffice at every width](../../rank-local-pairs.md)

## [How to compare the marked and plain collision scores at odd widths](../../rank-mask-ambiguity.md)

- Code · [`rank-mask-ambiguity.cpp`](../../rank-mask-ambiguity.cpp)

## [Ordinary mask pairs and reflection at one edge](../../rank-mask-bidirectional.md)

- Tests · [`test_rank_mask_bidirectional.py`](../../test_rank_mask_bidirectional.py)

## [Ordinary comparisons at distances three through twenty-two](../../rank-mask-branching.md)

- Tests · [`test_rank_mask_branching.py`](../../test_rank_mask_branching.py)

## [A centered flux ambiguity at width 49](../../rank-mask-centered.md)

- Tests · [`test_rank_mask_centered.py`](../../test_rank_mask_centered.py), [`test_rank_mask_centered_packed.py`](../../test_rank_mask_centered_packed.py)

## [Predicting only single collision bits in both directions](../../rank-mask-clock.md)

- Code · [`rank-mask-clock.py`](../../rank-mask-clock.py), [`rank_mask_clock.py`](../../rank_mask_clock.py), [`rank_relation.py`](../../rank_relation.py)
- Tests · [`test_rank_mask_clock.py`](../../test_rank_mask_clock.py), [`test_rank_relation.py`](../../test_rank_relation.py)

## [Requiring a change in amount and last site at the same tick](../../rank-mask-conflicts.md)

- Code · [`rank_mask_conflicts.py`](../../rank_mask_conflicts.py)
- Tests · [`test_rank_mask_conflicts.py`](../../test_rank_mask_conflicts.py)

## [A seven-site device that changes both the amount and the last site](../../rank-mask-device.md)

- Code · [`rank_mask_device.py`](../../rank_mask_device.py)
- Tests · [`test_rank_mask_device.py`](../../test_rank_mask_device.py)

## [Keeping only the minimum on long collision diagonals](../../rank-mask-diagonals.md)

- Code · [`rank_mask_diagonals.cpp`](../../rank_mask_diagonals.cpp), [`rank_mask_diagonals.py`](../../rank_mask_diagonals.py)
- Tests · [`test_rank_mask_diagonal_scores.py`](../../test_rank_mask_diagonal_scores.py), [`test_rank_mask_diagonals.py`](../../test_rank_mask_diagonals.py)

## [Only the paths that end inside a strip](../../rank-mask-endings.md)

- Code · [`rank_mask_endings.py`](../../rank_mask_endings.py)
- Tests · [`test_rank_mask_endings.py`](../../test_rank_mask_endings.py)

## [The spatial cost of unresolved current](../../rank-mask-errors.md)

- Code · [`rank_mask_errors.py`](../../rank_mask_errors.py)
- Tests · [`test_rank_mask_errors.py`](../../test_rank_mask_errors.py)

## [A common period at both ends of a packed lap](../../rank-mask-exterior.md)

- Code · [`rank_mask_exterior.cpp`](../../rank_mask_exterior.cpp)
- Tests · [`test_rank_mask_exterior.py`](../../test_rank_mask_exterior.py)

## [How many rows can share a strip of collision masks?](../../rank-mask-fibers.md)

- Code · [`rank_mask_fibers.py`](../../rank_mask_fibers.py)
- Tests · [`test_rank_mask_fibers.py`](../../test_rank_mask_fibers.py)

## [One bit per sampled strip and time](../../rank-mask-hash.md)

## [A head repetition test on one number per section](../../rank-mask-head.md)

## [Closed cycles with one long sixteen-zero return](../../rank-mask-head-cycle.md)

- Code · [`rank_mask_head_cycle.py`](../../rank_mask_head_cycle.py)
- Tests · [`test_rank_mask_head_cycle.py`](../../test_rank_mask_head_cycle.py)

## [A mass bound for consecutive large section heads](../../rank-mask-head-wedge.md)

- Tests · [`test_rank_mask_head_wedge.py`](../../test_rank_mask_head_wedge.py)

## [Intersections of through paths in the two time directions](../../rank-mask-incidence.md)

- Tests · [`test_rank_mask_incidence.py`](../../test_rank_mask_incidence.py)

## [Filling a missing collision mask from ordinary readings](../../rank-mask-interpolation.md)

- Tests · [`test_rank_mask_interpolation.py`](../../test_rank_mask_interpolation.py)

## [A single rectangle per reflection center](../../rank-mask-lag-centers.md)

## [Bounded ordinary mask scores with exponentially complex reflected diagonals](../../rank-mask-lag-open.md)

- Code · [`rank-mask-lag-open.py`](../../rank-mask-lag-open.py)

## [One parity of a diagonal minimum in both directions](../../rank-mask-lag-probes.md)

## [Ordinary mask readings at arbitrary simultaneous time shifts](../../rank-mask-lag-shifts.md)

- Code · [`rank-mask-lag-shifts.py`](../../rank-mask-lag-shifts.py)

## [Counting by the temporal separation of two independent mask choices](../../rank-mask-lags.md)

- Code · [`rank_mask_lags.py`](../../rank_mask_lags.py)
- Tests · [`test_rank_mask_lags.py`](../../test_rank_mask_lags.py)

## [A mask disagreement confined to two edges for linear time](../../rank-mask-localized.md)

- Tests · [`test_rank_mask_localized.py`](../../test_rank_mask_localized.py)

## [Two shifted drops supply the marks on one collision mask](../../rank-mask-marks.md)

- Code · [`rank-mask-marks.py`](../../rank-mask-marks.py)

## [Hidden currents with zero net flux and full rank reflection](../../rank-mask-open.md)

- Code · [`rank_mask_open.py`](../../rank_mask_open.py)
- Tests · [`test_rank_mask_open.py`](../../test_rank_mask_open.py)

## [An ordinary XOR test without adjacent comparisons](../../rank-mask-orientation.md)

- Tests · [`test_rank_mask_orientation.py`](../../test_rank_mask_orientation.py)

## [Counting from separate delayed parities of collision masks](../../rank-mask-parity.md)

- Tests · [`test_rank_mask_parity.py`](../../test_rank_mask_parity.py)

## [Large codes of currents behind identical collision masks](../../rank-mask-passages.md)

- Code · [`rank_mask_passages.py`](../../rank_mask_passages.py)
- Tests · [`test_rank_mask_passages.py`](../../test_rank_mask_passages.py)

## [Repetition on the noncollision clock forces many changes of amount](../../rank-mask-powers.md)

- Code · [`rank_mask_powers.cpp`](../../rank_mask_powers.cpp), [`rank_mask_powers.py`](../../rank_mask_powers.py)
- Tests · [`test_rank_mask_power_scan.py`](../../test_rank_mask_power_scan.py), [`test_rank_mask_powers.py`](../../test_rank_mask_powers.py)

## [Reading a missing birth bit at a later discharge](../../rank-mask-relay.md)

- Code · [`rank_mask_relay.py`](../../rank_mask_relay.py)
- Tests · [`test_rank_mask_relay.py`](../../test_rank_mask_relay.py)

## [One-bit tests on clipped snapshots](../../rank-mask-snapshots.md)

- Code · [`rank_mask_snapshots.py`](../../rank_mask_snapshots.py)
- Tests · [`test_rank_mask_snapshots.py`](../../test_rank_mask_snapshots.py)

## [Sparse differences encode all larger radii](../../rank-mask-survival.md)

- Tests · [`test_rank_mask_survival.py`](../../test_rank_mask_survival.py)

## [A common elapsed time at both boundaries](../../rank-mask-synchrony.md)

## [An exponential tail for pile lifetimes and mask decoding](../../rank-mask-transport.md)

- Code · [`rank_mask_transport.py`](../../rank_mask_transport.py)
- Tests · [`test_rank_mask_transport.py`](../../test_rank_mask_transport.py)

## [Two missing masks at even width](../../rank-mask-two-holes.md)

- Tests · [`test_rank_mask_two_holes.py`](../../test_rank_mask_two_holes.py)

## [Counting from typical one-bit comparisons of collision masks](../../rank-mask-xor.md)

- Tests · [`test_rank_mask_xor.py`](../../test_rank_mask_xor.py)

## [Counting with one mass history per cut](../../rank-mass-cuts.md)

- Code · [`rank_mass_cuts.py`](../../rank_mass_cuts.py)
- Tests · [`test_rank_mass_cuts.py`](../../test_rank_mass_cuts.py)

## [Marking only runs with multiple discharges](../../rank-multiple.md)

- Code · [`rank-multiple-check.py`](../../rank-multiple-check.py)

## [Only gaps with a multiple discharge on each side](../../rank-multiple-gaps.md)

## [Independent cuts for replaying a strip](../../rank-native-boundaries.md)

- Code · [`rank_native_boundaries.py`](../../rank_native_boundaries.py)
- Tests · [`test_rank_native_boundaries.py`](../../test_rank_native_boundaries.py)

## [Every native Catalan cycle with piles at most five has period dividing 180](../../rank-native-cap.md)

- Code · [`rank_native_cap.py`](../../rank_native_cap.py)
- Tests · [`test_rank_native_cap.py`](../../test_rank_native_cap.py)

## [Can the native shift occur in a packed window limit?](../../rank-native-census.md)

- Code · [`rank-native-census.cpp`](../../rank-native-census.cpp)
- Tests · [`test_rank_native_census.py`](../../test_rank_native_census.py)

## [A critical native shift visible on every single collision edge](../../rank-native-collision.md)

- Code · [`rank_native_collision.py`](../../rank_native_collision.py)
- Tests · [`test_rank_native_collision.py`](../../test_rank_native_collision.py)

## [A time record inside twenty low native cuts](../../rank-native-columns.md)

- Code · [`rank_native_columns.py`](../../rank_native_columns.py)
- Tests · [`test_rank_native_columns.py`](../../test_rank_native_columns.py)

## [Paying for releases of large piles](../../rank-native-discharges.md)

## [Four consecutive piles control the outgoing current](../../rank-native-drift.md)

- Code · [`rank_native_drift.py`](../../rank_native_drift.py)
- Tests · [`test_rank_native_drift.py`](../../test_rank_native_drift.py)

## [An excess test for positive entropy in a native limit](../../rank-native-excess.md)

- Tests · [`test_rank_native_excess.py`](../../test_rank_native_excess.py)

## [A finite spatial scale for the native excess test](../../rank-native-excess-scale.md)

## [Low height forces periodic motion in the native sectors](../../rank-native-height.md)

- Code · [`rank_native_height.py`](../../rank_native_height.py)
- Tests · [`test_rank_native_height.py`](../../test_rank_native_height.py)

## [Choosing release cuts independently in each short window](../../rank-native-interleave.md)

- Tests · [`test_rank_native_interleave.py`](../../test_rank_native_interleave.py)

## [Short mass histories from counts of releases](../../rank-native-mixed.md)

- Code · [`rank_native_mixed.py`](../../rank_native_mixed.py)
- Tests · [`test_rank_native_mixed.py`](../../test_rank_native_mixed.py)

## [A fixed left boundary forces period twelve at low height](../../rank-native-wall.md)

- Code · [`rank_native_wall.py`](../../rank_native_wall.py)
- Tests · [`test_rank_native_wall.py`](../../test_rank_native_wall.py)

## [Many offsets force frequent visible drops](../../rank-offset-drops.md)

## [The same two displaced patterns throughout a forest of particle interactions](../../rank-offset-forest.md)

## [When do two simple edge histories become complicated together?](../../rank-offsets.md)

- Code · [`rank-offsets.cpp`](../../rank-offsets.cpp)

## [A strict growth bound for linear-time ordered covers](../../rank-ordered-capacity.md)

- Code · [`rank_ordered_capacity.py`](../../rank_ordered_capacity.py)
- Tests · [`test_rank_ordered_capacity.py`](../../test_rank_ordered_capacity.py)

## [Counting with marks only on collisions at even width](../../rank-positive.md)

- Code · [`rank-positive-check.py`](../../rank-positive-check.py), [`rank_positive.py`](../../rank_positive.py)
- Tests · [`test_rank_positive.py`](../../test_rank_positive.py)

## [Moving singletons separate marked masks from pairs](../../rank-positive-strip.md)

- Code · [`rank-positive-strip.py`](../../rank-positive-strip.py)

## [Can several nested repetitions hit the same tick?](../../rank-power-box.md)

- Code · [`rank_power_box.py`](../../rank_power_box.py)
- Tests · [`test_rank_power_box.py`](../../test_rank_power_box.py)

## [Counting with independent nested repetitions on the collision clocks](../../rank-power-clock.md)

- Code · [`rank_power_clock.py`](../../rank_power_clock.py)
- Tests · [`test_rank_power_clock.py`](../../test_rank_power_clock.py)

## [A separation on eleven open columns](../../rank-power-strip.md)

- Code · [`rank-column-left-check.py`](../../rank-column-left-check.py)

## [A nonlinear target for a sum of arbitrary grammar words](../../rank-power-sum.md)

- Code · [`rank_power_sum.py`](../../rank_power_sum.py)
- Tests · [`test_rank_power_sum.py`](../../test_rank_power_sum.py)

## [Repeated subsequences in the visible counter](../../rank-power-windows.md)

- Code · [`rank_power_windows.py`](../../rank_power_windows.py)
- Tests · [`test_rank_power_windows.py`](../../test_rank_power_windows.py)

## [Find and compare nested repetitions on separate clocks](../../rank-power-words.md)

- Code · [`local_history_words.py`](../../local_history_words.py), [`rank_power_words.py`](../../rank_power_words.py)
- Tests · [`test_rank_power_words.py`](../../test_rank_power_words.py)

## [Synchronizing two compressed words by a variable-length prefix code](../../rank-prefix-code.md)

## [A bound on the period from the first component alone and repeated prefixes](../../rank-prefix-duration.md)

- Code · [`rank_prefix_duration.cpp`](../../rank_prefix_duration.cpp)
- Tests · [`rank_prefix_duration_tests.py`](../../rank_prefix_duration_tests.py)

## [Disjoint excursions of autonomous prefixes](../../rank-prefix-excursions.md)

- Code · [`rank_prefix_excursions.py`](../../rank_prefix_excursions.py), [`sixteen_section.py`](../../sixteen_section.py)
- Tests · [`rank_prefix_excursions_tests.py`](../../rank_prefix_excursions_tests.py)

## [Driving a prefix only at births of its last site](../../rank-prefix-input.md)

- Code · [`rank-prefix-input.py`](../../rank-prefix-input.py)

## [Repeated prefixes at a kernel cut](../../rank-prefix-kernel.md)

- Code · [`rank_prefix_kernel.py`](../../rank_prefix_kernel.py)
- Tests · [`rank_prefix_kernel_tests.py`](../../rank_prefix_kernel_tests.py)

## [Reaching other contact endpoints from the first component](../../rank-prefix-reach.md)

- Code · [`rank_merge_measure.cpp`](../../rank_merge_measure.cpp)
- Tests · [`rank_prefix_reach_tests.py`](../../rank_prefix_reach_tests.py)

## [Moving one half of a packed trajectory in time](../../rank-prefix-splice.md)

- Code · [`rank-prefix-splice.cpp`](../../rank-prefix-splice.cpp), [`rank-prefix-splice.py`](../../rank-prefix-splice.py), [`repeat_scale.h`](../../repeat_scale.h), [`support_pairs.py`](../../support_pairs.py)

## [A product test from local repetitions of a shared word](../../rank-product-alignment.md)

- Code · [`rank_product_alignment.py`](../../rank_product_alignment.py)
- Tests · [`test_rank_product_alignment.py`](../../test_rank_product_alignment.py)

## [Measuring product checks on aligned schedule components](../../rank-product-alignment-census.md)

- Code · [`rank_product_alignment_census.cpp`](../../rank_product_alignment_census.cpp), [`repeat_scale.h`](../../repeat_scale.h)
- Tests · [`test_rank_product_alignment_census.py`](../../test_rank_product_alignment_census.py)

## [A hard product check on compressed candidate strips](../../rank-product-barrier.md)

- Code · [`rank-product-barrier.py`](../../rank-product-barrier.py)

## [Five tapes with independent time and mass groups at even width](../../rank-product-even.md)

- Code · [`rank-product-even-check.py`](../../rank-product-even-check.py), [`rank-product-even.py`](../../rank-product-even.py)

## [Checking independent periodic discharges without forming a joint word](../../rank-product-progressions.md)

- Code · [`rank-product-progressions-check.py`](../../rank-product-progressions-check.py), [`rank-product-progressions.py`](../../rank-product-progressions.py)

## [Checking a product against a sum of compressed words](../../rank-product-sum.md)

- Code · [`rank_product_sum.py`](../../rank_product_sum.py)
- Tests · [`test_rank_product_sum.py`](../../test_rank_product_sum.py)

## [Reuse a product even when the schedule changes](../../rank-product-windows.md)

- Code · [`local_history_words.py`](../../local_history_words.py), [`rank_product_windows.py`](../../rank_product_windows.py), [`rank_window_visible.py`](../../rank_window_visible.py)
- Tests · [`test_rank_product_windows.py`](../../test_rank_product_windows.py), [`test_rank_window_visible.py`](../../test_rank_window_visible.py)

## [Ordered endpoints and the exact nesting depth](../../rank-queues.md)

- Code · [`rank_queues.py`](../../rank_queues.py)
- Tests · [`test_rank_queues.py`](../../test_rank_queues.py)

## [Repeated pairs of full covers with new factors on both sides](../../rank-rate.md)

- Code · [`rank-rate.py`](../../rank-rate.py)

## [A short period for hidden discharges on a strip of unit gaps](../../rank-schedule-period.md)

- Code · [`rank-schedule-period.py`](../../rank-schedule-period.py)

## [One or two discharge marks for an entire chain](../../rank-schedule-period-chains.md)

- Code · [`rank-schedule-period-chains.py`](../../rank-schedule-period-chains.py)

## [A physical suffix forces identical sections in a binary family](../../rank-section-binary.md)

- Code · [`rank_section_binary.py`](../../rank_section_binary.py)
- Tests · [`test_rank_section_binary.py`](../../test_rank_section_binary.py)

## [An unconditional bound for the section mask and its first extensions](../../rank-section-capacity.md)

- Code · [`rank_section_capacity.py`](../../rank_section_capacity.py)
- Tests · [`test_rank_section_capacity.py`](../../test_rank_section_capacity.py)

## [Physical branching at delay thirteen for gaps of four and six](../../rank-section-carry.md)

- Code · [`rank_section_carry.py`](../../rank_section_carry.py)

## [How many section bits are forced by the packed opening?](../../rank-section-connector.md)

- Code · [`rank_section_connector.cpp`](../../rank_section_connector.cpp)

## [Mass cost of a moving hole sequence](../../rank-section-current.md)

- Code · [`rank_section_current.py`](../../rank_section_current.py)

## [Fresh two-sided cycles across packed widths](../../rank-section-cycles.md)

- Code · [`rank_section_cycles.py`](../../rank_section_cycles.py)
- Tests · [`rank_section_cycles_tests.py`](../../rank_section_cycles_tests.py)

## [Spacing of the two opposite double discharges](../../rank-section-double.md)

- Code · [`rank_section_double.py`](../../rank_section_double.py)

## [Variable first and last gaps in the binary delay test](../../rank-section-endpoints.md)

- Code · [`rank_section_endpoints.py`](../../rank_section_endpoints.py)

## [A second support test for gaps of three and four](../../rank-section-endpoints-physical.md)

- Code · [`rank_section_endpoints_physical.py`](../../rank_section_endpoints_physical.py)

## [Filtering the packed section word across widths](../../rank-section-filters.md)

- Code · [`rank_section_filters.py`](../../rank_section_filters.py)
- Tests · [`rank_section_filters_tests.py`](../../rank_section_filters_tests.py)

## [How far can a repeating gap count lift the period?](../../rank-section-lift.md)

- Code · [`rank_section_lift.py`](../../rank_section_lift.py)
- Tests · [`test_rank_section_lift.py`](../../test_rank_section_lift.py)

## [Verifying compressed section lengths with arbitrary endpoint gaps](../../rank-section-linear.md)

- Code · [`rank_section_linear.py`](../../rank_section_linear.py)
- Tests · [`test_rank_section_linear.py`](../../test_rank_section_linear.py)

## [A second gap state across opposite doubles](../../rank-section-links.md)

- Code · [`rank_section_links.py`](../../rank_section_links.py)

## [Repeated packed openings at the head and in isolated intervals](../../rank-section-restarts.md)

- Code · [`rank_section_restarts.py`](../../rank_section_restarts.py)
- Tests · [`rank_section_restarts_tests.py`](../../rank_section_restarts_tests.py)

## [Returning an open prefix through all ones](../../rank-section-root.md)

- Code · [`rank_section_root.py`](../../rank_section_root.py)
- Tests · [`rank_section_root_tests.py`](../../rank_section_root_tests.py)

## [A necessary extra discharge after the delay-thirteen stop](../../rank-section-second-stop.md)

- Code · [`rank_section_second_stop.py`](../../rank_section_second_stop.py)

## [Repeated endpoint pairs give a linear period bound](../../rank-section-tape.md)

- Code · [`rank_section_tape.py`](../../rank_section_tape.py)
- Tests · [`test_rank_section_tape.py`](../../test_rank_section_tape.py)

## [How long do the first m minus one particles agree?](../../rank-shadow.md)

- Code · [`local_history_words.py`](../../local_history_words.py), [`rank_shadow.cpp`](../../rank_shadow.cpp), [`rank_shadow.py`](../../rank_shadow.py)
- Tests · [`rank_shadow_tests.py`](../../rank_shadow_tests.py)

## [When the six extra particles run independently](../../rank-shadow-gap.md)

- Code · [`rank-shadow-gap.cpp`](../../rank-shadow-gap.cpp), [`rank_shadow_gap.py`](../../rank_shadow_gap.py)
- Tests · [`rank_shadow_gap_tests.py`](../../rank_shadow_gap_tests.py)

## [Six extra particles can follow at most two shorter laps](../../rank-shadow-tail.md)

- Code · [`rank-shadow-tail.py`](../../rank-shadow-tail.py)

## [Adding child durations without interleaving the stays](../../rank-siblings.md)

- Code · [`rank_siblings.py`](../../rank_siblings.py)
- Tests · [`test_rank_siblings.py`](../../test_rank_siblings.py)

## [Exchanging the two sides of a silent gap](../../rank-silent-splice.md)

- Code · [`rank-silent-splice.py`](../../rank-silent-splice.py)

## [Episode lengths from single collision masks at even width](../../rank-single-even.md)

- Code · [`rank-single-even-check.py`](../../rank-single-even-check.py)

## [Checking only positive gains against single collision masks](../../rank-single-reflect.md)

- Code · [`idle_edges.py`](../../idle_edges.py), [`rank-single-reflect-check.py`](../../rank-single-reflect-check.py), [`rank-single-reflect.py`](../../rank-single-reflect.py)

## [A verifier with separate first and last discharges at even width](../../rank-single-reflect-even.md)

- Code · [`idle_edges.py`](../../idle_edges.py), [`rank-single-reflect-even-check.py`](../../rank-single-reflect-even-check.py), [`rank-single-reflect-even.py`](../../rank-single-reflect-even.py)

## [A local obstruction to aligning the two episode words](../../rank-single-reflect-obstruction.md)

- Code · [`rank-single-reflect-obstruction.py`](../../rank-single-reflect-obstruction.py)

## [One disjointness test per site on the list of selected drops](../../rank-singletons.md)

- Code · [`rank_singletons.py`](../../rank_singletons.py)
- Tests · [`test_rank_singletons.py`](../../test_rank_singletons.py)

## [Sole-discharge marks can separate from plain masks](../../rank-sole-strip.md)

- Code · [`rank-column-left-check.py`](../../rank-column-left-check.py), [`rank-sole-strip.py`](../../rank-sole-strip.py)

## [How far can isolation alone bound an individual profile?](../../rank-source-grafting.md)

- Tests · [`rank_source_grafting_tests.py`](../../rank_source_grafting_tests.py)

## [One opening predictor for both ends of a packed source](../../rank-source-reflection.md)

- Code · [`rank_source_reflection.py`](../../rank_source_reflection.py)
- Tests · [`rank_source_reflection_tests.py`](../../rank_source_reflection_tests.py)

## [Delays at rank two allow every suffix after the packed ramp](../../rank-source-steering.md)

- Tests · [`rank_source_steering_tests.py`](../../rank_source_steering_tests.py)

## [Distinguishing the same windows on a whole interval of edges](../../rank-spread-code.md)

- Tests · [`test_rank_spread_code.py`](../../test_rank_spread_code.py)

## [How far can a complicated collision history be confined?](../../rank-spread-edges.md)

- Code · [`rank-spread-edges.py`](../../rank-spread-edges.py)

## [Many covers inside one trajectory with a short periodic suffix](../../rank-spread-pairs.md)

- Code · [`rank-spread-check.py`](../../rank-spread-check.py)

## [A common period on all the omitted suffixes of a cover tree](../../rank-spread-period.md)

- Code · [`rank-spread-example.py`](../../rank-spread-example.py)

## [Every crossing pair must change its displacement](../../rank-spread-rectangle.md)

## [Many edges must realize different offsets in the same windows](../../rank-spread-simultaneous.md)

## [A fixed suffix or independent periodic strips on the same lap](../../rank-spread-tail.md)

- Code · [`rank-spread-tail.py`](../../rank-spread-tail.py)

## [A binary tree of equal covers with common ranges at each level](../../rank-spread-tree.md)

## [Independent visits at both ends of a fixed time delay](../../rank-spread-visit.md)

- Code · [`rank-spread-visit.py`](../../rank-spread-visit.py)

## [Overlapping tests for repeated excursions with an unchanged buffer](../../rank-strip-capacity.md)

- Code · [`rank_strip_capacity.py`](../../rank_strip_capacity.py)
- Tests · [`test_rank_strip_capacity.py`](../../test_rank_strip_capacity.py)

## [Synchronizing the next ranks at repeated excursions](../../rank-strip-clocks.md)

- Code · [`rank_strip_clocks.py`](../../rank_strip_clocks.py)
- Tests · [`test_rank_strip_clocks.py`](../../test_rank_strip_clocks.py)

## [Repeated whole excursions and their spacing on a chosen set of outputs](../../rank-strip-density.md)

- Code · [`rank_strip_density.py`](../../rank_strip_density.py)
- Tests · [`test_rank_strip_density.py`](../../test_rank_strip_density.py)

## [Distinguishing isolated strips by their unlabelled collisions](../../rank-strip-entropy.md)

- Code · [`rank_strip_entropy.py`](../../rank_strip_entropy.py)
- Tests · [`test_rank_strip_entropy.py`](../../test_rank_strip_entropy.py)

## [Propagating productive prefixes to shorter packed laps](../../rank-strip-lifts.md)

- Code · [`rank_strip_lifts.py`](../../rank_strip_lifts.py)
- Tests · [`test_rank_strip_lifts.py`](../../test_rank_strip_lifts.py)

## [Counting with clipped powers of connected strips](../../rank-strip-queries.md)

- Code · [`rank_strip_queries.py`](../../rank_strip_queries.py)
- Tests · [`test_rank_strip_queries.py`](../../test_rank_strip_queries.py)

## [Simple unordered sums can hide every individual word](../../rank-sum-words.md)

- Code · [`rank-sum-words.py`](../../rank-sum-words.py)

## [Delaying the entire suffix at a fixed tick rate](../../rank-support-offset.md)

- Code · [`rank-support-offset.py`](../../rank-support-offset.py)

## [The entire orbit partition from a sparse alternating matrix](../../rank-surface.md)

- Code · [`rank_surface.py`](../../rank_surface.py)
- Tests · [`test_rank_surface.py`](../../test_rank_surface.py)

## [How many histories can be seen outside a hidden interval?](../../rank-trace-capacity.md)

- Code · [`rank_trace_capacity.py`](../../rank_trace_capacity.py)
- Tests · [`test_rank_trace_capacity.py`](../../test_rank_trace_capacity.py)

## [Bounding exterior histories by two moving cuts](../../rank-trace-prefix.md)

## [Counting exterior histories by the hidden width alone](../../rank-trace-width.md)

- Tests · [`test_rank_trace_width.py`](../../test_rank_trace_width.py)

## [Carrying an isolated component past prediction errors](../../rank-transfer-components.md)

- Code · [`rank-transfer-components.py`](../../rank-transfer-components.py)

## [Descending to individual sites of isolated cycles](../../rank-transfer-descent.md)

## [Predicting isolated sources with one clock for the whole row](../../rank-transfer-phase.md)

## [Keep the entire prefix until a head is used directly](../../rank-transfer-prefix.md)

- Tests · [`rank_transfer_prefix_tests.py`](../../rank_transfer_prefix_tests.py)

## [Individual long profiles suffice under endpoint prediction](../../rank-transfer-seeds.md)

- Tests · [`rank_transfer_seeds_tests.py`](../../rank_transfer_seeds_tests.py)

## [Pool a descent target once, regardless of the path](../../rank-transfer-union.md)

## [Descend only on observed intervals of the packed orbit](../../rank-transfer-windows.md)

- Tests · [`rank_transfer_windows_tests.py`](../../rank_transfer_windows_tests.py)

## [One distance for reflected comparisons with a triple](../../rank-triple-backward.md)

- Code · [`rank_triple_backward.py`](../../rank_triple_backward.py)
- Tests · [`test_rank_triple_backward.py`](../../test_rank_triple_backward.py)

## [Linear error through a chain of triple readings at even widths](../../rank-triple-chain.md)

- Tests · [`test_rank_triple_chain.py`](../../test_rank_triple_chain.py)

## [Triple readings can hide a required diagonal](../../rank-triple-gate-obstruction.md)

- Tests · [`test_rank_triple_gate_obstruction.py`](../../test_rank_triple_gate_obstruction.py)

## [A diagonal rule at both parities](../../rank-triple-gates.md)

- Code · [`rank_triple_gates.py`](../../rank_triple_gates.py)
- Tests · [`test_rank_triple_gates.py`](../../test_rank_triple_gates.py)

## [Passing ordinary triples across an arbitrarily wide even strip](../../rank-triple-min-plus.md)

- Tests · [`test_rank_triple_min_plus.py`](../../test_rank_triple_min_plus.py)

## [Four cuts for triple occupancy, two at even width](../../rank-triple-predict.md)

- Code · [`rank-triple-predict.py`](../../rank-triple-predict.py)

## [An open prefix can defeat every erasure choice](../../rank-triple-section.md)

- Tests · [`test_rank_triple_section.py`](../../test_rank_triple_section.py)

## [Sending the signed triple reading one site to the right](../../rank-triple-stream.md)

- Code · [`rank_triple_stream.py`](../../rank_triple_stream.py)
- Tests · [`test_rank_triple_stream.py`](../../test_rank_triple_stream.py)

## [Two unshifted binary comparisons at every width](../../rank-triple-xor.md)

- Tests · [`test_rank_triple_xor.py`](../../test_rank_triple_xor.py)

## [Counting on the episodes visible from the next site](../../rank-visible.md)

- Code · [`rank-visible-check.py`](../../rank-visible-check.py), [`rank_visible.py`](../../rank_visible.py)
- Tests · [`test_rank_visible.py`](../../test_rank_visible.py)

## [A fifth pair of shifts forced by the visible mark](../../rank-visible-align.md)

## [One pair for the last discharge](../../rank-visible-amount.md)

## [Two exact tests for exchanging parts of a packed lap](../../rank-visible-splice.md)

- Code · [`rank-visible-splice.py`](../../rank-visible-splice.py)

## [Three simultaneous shifts forced by the visible mark](../../rank-visible-triangle.md)

## [A local test for dispensing with the wait list](../../rank-wait-context.md)

- Code · [`rank_wait_context.py`](../../rank_wait_context.py)
- Tests · [`test_rank_wait_context.py`](../../test_rank_wait_context.py)

## [Three simultaneous repetitions are necessary for a large prediction cost](../../rank-wait-phases.md)

- Code · [`rank-wait-phases.py`](../../rank-wait-phases.py)

## [Positive wait lengths alone suffice alongside the collision masks](../../rank-wait-positive.md)

- Code · [`rank_wait_positive.py`](../../rank_wait_positive.py)
- Tests · [`test_rank_wait_positive.py`](../../test_rank_wait_positive.py)

## [Only conflicts inside long repetitions can obstruct prediction](../../rank-wait-powers.md)

## [Hiding silent waits with a rounded gap clock](../../rank-wait-rounded.md)

- Code · [`rank-wait-rounded.py`](../../rank-wait-rounded.py)

## [Locating the positive waits on the sender's list](../../rank-wait-sender.md)

- Code · [`rank-wait-sender.py`](../../rank-wait-sender.py)

## [One numerical wait list on the longer visible episodes](../../rank-wait-subsequence.md)

- Code · [`rank-wait-subsequence.py`](../../rank-wait-subsequence.py)

## [Two unmarked lists suffice with one sparse bit on collisions](../../rank-wait-two-lengths.md)

- Code · [`rank-wait-two-lengths.py`](../../rank-wait-two-lengths.py)

## [Repetition from ordered site updates on either side of a moving wall](../../rank-wall.md)

- Code · [`rank_wall.py`](../../rank_wall.py)
- Tests · [`rank_wall_tests.py`](../../rank_wall_tests.py)

## [Adaptive support queries beside an arbitrary moving wall](../../rank-wall-support.md)

- Code · [`rank_wall_support.py`](../../rank_wall_support.py)
- Tests · [`rank_wall_support_tests.py`](../../rank_wall_support_tests.py)

## [Counting interacting particles in sliding windows](../../rank-window.md)

- Code · [`rank_window_measure.cpp`](../../rank_window_measure.cpp)
- Tests · [`rank_window_tests.py`](../../rank_window_tests.py)

## [Covering sampled prefixes by short arcs on isolated orbits](../../rank-window-arcs.md)

- Code · [`rank_window_arcs.py`](../../rank_window_arcs.py)
- Tests · [`rank_window_arcs_tests.py`](../../rank_window_arcs_tests.py)

## [Absorbing the shift of the last amount](../../rank-window-correction.md)

- Code · [`rank_window_visible.py`](../../rank_window_visible.py)

## [The two clocks must admit the same delays](../../rank-window-delays.md)

## [One majority row per adjacent pair of time blocks](../../rank-window-majority.md)

- Code · [`rank_window_measure.cpp`](../../rank_window_measure.cpp)
- Tests · [`rank_window_majority_tests.py`](../../rank_window_majority_tests.py)

## [What the head predictions imply for rank counting](../../rank-window-transfer.md)

- Code · [`rank_window_transfer.py`](../../rank_window_transfer.py)
- Tests · [`rank_window_transfer_tests.py`](../../rank_window_transfer_tests.py)

## [A Fredkin sweep and an idle-layer clock](../../facilitated-sweep.md)

- Code · [`facilitated_sweep.py`](../../facilitated_sweep.py)
- Tests · [`test_facilitated_sweep.py`](../../test_facilitated_sweep.py)

## [Unit-speed walkers and the choices at their peaks](../../gap-walks.md)

- Code · [`gap_walks.py`](../../gap_walks.py)
- Tests · [`test_gap_walks.py`](../../test_gap_walks.py)

## [Random access from peak choices without numerical clocks](../../gap-peaks.md)

- Code · [`gap_peaks.py`](../../gap_peaks.py)
- Tests · [`test_gap_peaks.py`](../../test_gap_peaks.py)

## [A timing obstruction for separate peak words](../../peak-clock-obstruction.md)

- Tests · [`test_peak_clock_obstruction.py`](../../test_peak_clock_obstruction.py)

## [An all-width transfer on prefix increments](../../gap-transfer.md)

- Code · [`gap_transfer.py`](../../gap_transfer.py), [`gap_transfer_bound.py`](../../gap_transfer_bound.py)
- Tests · [`test_gap_transfer.py`](../../test_gap_transfer.py)

## [Subset chains and the trees traced by individual gates](../../subset-promotion.md)

- Code · [`subset_promotion.py`](../../subset_promotion.py)
- Tests · [`test_subset_promotion.py`](../../test_subset_promotion.py)

## [A shorter Boolean occupation with all the directed particle moves](../../subset-trade.md)

- Code · [`subset_trade.py`](../../subset_trade.py)
- Tests · [`test_subset_trade.py`](../../test_subset_trade.py)

## [Two rotations of balanced binary words](../../necklace-rotations.md)

- Code · [`necklace_rotations.py`](../../necklace_rotations.py)
- Tests · [`test_necklace_rotations.py`](../../test_necklace_rotations.py)

## [Four parallel relaxations](../../parallel-relaxations.md)

- Code · [`short_cycle_count.py`](../../short_cycle_count.py)
- Audit · [`near_mass_audit.py`](../../near_mass_audit.py)
- Data · [`boundary-input-audit.json`](../../results/boundary-input-audit.json), [`near-mass-near.jsonl`](../../results/near-mass-near.jsonl), [`short-cycle-counts.json`](../../results/short-cycle-counts.json)

## [Certified canonical bounds and an abstraction obstruction](../../canonical-period-bounds.md)

- Code · [`canonical_period_bounds.py`](../../canonical_period_bounds.py)
- Tests · [`test_canonical_period_bounds.py`](../../test_canonical_period_bounds.py)
- Audit · [`canonical_bounds_audit.py`](../../canonical_bounds_audit.py)
- Data · [`canonical-period-bounds.jsonl`](../../results/canonical-period-bounds.jsonl)

## [The width-69 repetition is controlled by a shared width-42 wait](../../canonical69-shared-wait.md)

- Code · [`canonical69_shared_wait.py`](../../canonical69_shared_wait.py)
- Tests · [`test_canonical69_shared_wait.py`](../../test_canonical69_shared_wait.py)
- Audit · [`canonical69_shared_wait_audit.py`](../../canonical69_shared_wait_audit.py)
- Data · [`canonical69-shared-wait.json`](../../results/canonical69-shared-wait.json)

## [Separate binary histories by action and pile size](../../carry-return-actions.md)

- Code · [`carry_return_actions.py`](../../carry_return_actions.py)
- Tests · [`test_carry_return_actions.py`](../../test_carry_return_actions.py)

## [Isolated site activations give exactly the rank endpoints](../../carry-return-activation.md)

- Code · [`carry_return_activation.py`](../../carry_return_activation.py)
- Tests · [`test_carry_return_activation.py`](../../test_carry_return_activation.py)

## [Aligning two candidate suffix repetitions](../../carry-return-alignment.md)

- Code · [`carry_return_alignment.cpp`](../../carry_return_alignment.cpp), [`carry_return_alignment.py`](../../carry_return_alignment.py)
- Tests · [`carry_return_alignment_test.py`](../../carry_return_alignment_test.py)

## [One possible midpoint per deletion gap](../../carry-return-centers.md)

- Code · [`carry_return_centers.py`](../../carry_return_centers.py)
- Tests · [`carry_return_centers_test.py`](../../carry_return_centers_test.py)

## [Colored unmatched zeros on a Fredkin window](../../carry-return-colors.md)

- Code · [`carry_return_colors.py`](../../carry_return_colors.py), [`carry_return_pattern_measure.cpp`](../../carry_return_pattern_measure.cpp)
- Tests · [`test_carry_return_colors.py`](../../test_carry_return_colors.py), [`test_carry_return_pattern_measure.py`](../../test_carry_return_pattern_measure.py)

## [A countdown for circular lifts and finite inverse sweeps](../../carry-return-counter.md)

- Code · [`carry_return_counter.py`](../../carry_return_counter.py)
- Tests · [`carry_return_counter_test.py`](../../carry_return_counter_test.py)

## [A uniform cutoff for the prime lengths between circular lifts](../../carry-return-erosion.md)

- Code · [`carry_return_erosion.py`](../../carry_return_erosion.py)
- Tests · [`carry_return_erosion_test.py`](../../carry_return_erosion_test.py)

## [Counting only the substrings that cannot be split into lanes](../../carry-return-exceptional.md)

- Code · [`carry_return_exceptional.h`](../../carry_return_exceptional.h), [`carry_return_exceptional.py`](../../carry_return_exceptional.py), [`carry_return_progression_measure.cpp`](../../carry_return_progression_measure.cpp)
- Tests · [`test_carry_return_exceptional.py`](../../test_carry_return_exceptional.py), [`test_carry_return_progression_measure.py`](../../test_carry_return_progression_measure.py)

## [Discharges and moving gaps](../../carry-return-gaps.md)

- Code · [`carry_return_bits.py`](../../carry_return_bits.py), [`carry_return_gains.py`](../../carry_return_gains.py), [`carry_return_gaps.py`](../../carry_return_gaps.py), [`carry_return_masks.py`](../../carry_return_masks.py), [`local_history_words.py`](../../local_history_words.py)
- Tests · [`test_carry_return_bits.py`](../../test_carry_return_bits.py), [`test_carry_return_gains.py`](../../test_carry_return_gains.py), [`test_carry_return_gaps.py`](../../test_carry_return_gaps.py), [`test_carry_return_masks.py`](../../test_carry_return_masks.py)

## [Stopping a phase prediction at its first certified hit](../../carry-return-halt.md)

- Code · [`carry_return_halt.py`](../../carry_return_halt.py)
- Tests · [`test_carry_return_halt.py`](../../test_carry_return_halt.py)

## [Excluding return times by moving ranks in one eroding prefix](../../carry-return-layers.md)

- Code · [`carry_return_layers.cpp`](../../carry_return_layers.cpp)
- Tests · [`carry_return_layers_test.py`](../../carry_return_layers_test.py)

## [Testing a sum of separately compressed words](../../carry-return-linear.md)

- Code · [`carry_return_linear.py`](../../carry_return_linear.py), [`local_history_words.py`](../../local_history_words.py)
- Tests · [`test_carry_return_linear.py`](../../test_carry_return_linear.py)

## [Matching and sparse row reduction for phase determinants](../../carry-return-minors.md)

- Code · [`carry_return_minors.py`](../../carry_return_minors.py), [`phase_minors.py`](../../phase_minors.py)
- Tests · [`test_carry_return_minors.py`](../../test_carry_return_minors.py), [`test_phase_minors.py`](../../test_phase_minors.py)

## [Concatenation grammars with interleaved terminals](../../carry-return-nested.md)

- Code · [`carry_return_nested.py`](../../carry_return_nested.py), [`carry_return_nested_words.py`](../../carry_return_nested_words.py), [`carry_return_progression_measure.cpp`](../../carry_return_progression_measure.cpp), [`local_history_words.py`](../../local_history_words.py)
- Tests · [`test_carry_return_nested.py`](../../test_carry_return_nested.py), [`test_carry_return_nested_words.py`](../../test_carry_return_nested_words.py), [`test_carry_return_progression_measure.py`](../../test_carry_return_progression_measure.py)

## [Global observations on separate bit histories](../../carry-return-observers.md)

- Code · [`carry_return_observers.py`](../../carry_return_observers.py)
- Tests · [`test_carry_return_observers.py`](../../test_carry_return_observers.py)

## [All opening labels survive a change of scan](../../carry-return-openings.md)

- Code · [`carry_return_openings.py`](../../carry_return_openings.py)
- Tests · [`carry_return_openings_test.py`](../../carry_return_openings_test.py)

## [Counting a packed lap with separate binary pattern indicators](../../carry-return-patterns.md)

- Code · [`carry_return_parity.py`](../../carry_return_parity.py), [`carry_return_pattern_measure.cpp`](../../carry_return_pattern_measure.cpp), [`carry_return_patterns.py`](../../carry_return_patterns.py), [`carry_return_sparse.h`](../../carry_return_sparse.h), [`local_history_words.py`](../../local_history_words.py)
- Tests · [`test_carry_return_parity.py`](../../test_carry_return_parity.py), [`test_carry_return_pattern_measure.py`](../../test_carry_return_pattern_measure.py), [`test_carry_return_patterns.py`](../../test_carry_return_patterns.py)

## [Recovering transfer markers from peak choices](../../carry-return-peak-marks.md)

- Code · [`carry_return_peak_marks.py`](../../carry_return_peak_marks.py), [`support_pairs.py`](../../support_pairs.py)
- Tests · [`test_carry_return_peak_marks.py`](../../test_carry_return_peak_marks.py)

## [Sharing earlier fragments across recursive stride attempts](../../carry-return-pooled.md)

- Code · [`carry_return_pooled.py`](../../carry_return_pooled.py)
- Tests · [`test_carry_return_pooled.py`](../../test_carry_return_pooled.py)

## [Particle visits separated by sampled suffix minima](../../carry-return-profiles.md)

- Code · [`carry_return_profiles.py`](../../carry_return_profiles.py)
- Tests · [`test_carry_return_profiles.py`](../../test_carry_return_profiles.py)

## [Discovering local choices of Fredkin windows](../../carry-return-relay.md)

- Code · [`carry_return_pattern_measure.cpp`](../../carry_return_pattern_measure.cpp), [`carry_return_relay.py`](../../carry_return_relay.py)
- Tests · [`test_carry_return_pattern_measure.py`](../../test_carry_return_pattern_measure.py), [`test_carry_return_relay.py`](../../test_carry_return_relay.py)

## [A unit-removal form of the whole weighted family](../../carry-return-removal.md)

- Code · [`carry_return_removal.py`](../../carry_return_removal.py)
- Tests · [`carry_return_removal_test.py`](../../carry_return_removal_test.py)

## [Separate clocks for gap roles and consecutive zero pairs](../../carry-return-roles.md)

- Code · [`carry_return_role_measure.cpp`](../../carry_return_role_measure.cpp), [`carry_return_roles.py`](../../carry_return_roles.py)
- Tests · [`test_carry_return_role_measure.py`](../../test_carry_return_role_measure.py), [`test_carry_return_roles.py`](../../test_carry_return_roles.py)

## [A rotation inside every value carry](../../carry-return-rotation.md)

- Code · [`carry_return_rotation.py`](../../carry_return_rotation.py)
- Tests · [`carry_return_rotation_test.py`](../../carry_return_rotation_test.py)

## [Active cuts without storing neighbor names](../../carry-return-routes.md)

- Code · [`carry_return_branches.py`](../../carry_return_branches.py), [`carry_return_routes.py`](../../carry_return_routes.py)
- Tests · [`test_carry_return_branches.py`](../../test_carry_return_branches.py), [`test_carry_return_routes.py`](../../test_carry_return_routes.py)

## [Finding groups of wires that determine each other](../../carry-return-sensors.md)

- Code · [`carry_return_sensor_count.py`](../../carry_return_sensor_count.py), [`carry_return_sensors.py`](../../carry_return_sensors.py)
- Tests · [`test_carry_return_sensor_count.py`](../../test_carry_return_sensor_count.py), [`test_carry_return_sensors.py`](../../test_carry_return_sensors.py)

## [Reading a trajectory split by arbitrary local states](../../carry-return-stacks.md)

- Code · [`carry_return_counter_stacks.py`](../../carry_return_counter_stacks.py), [`carry_return_stacks.py`](../../carry_return_stacks.py)
- Tests · [`test_carry_return_counter_stacks.py`](../../test_carry_return_counter_stacks.py), [`test_carry_return_stacks.py`](../../test_carry_return_stacks.py)

## [Active profile visits with one group per idle interval](../../carry-return-stars.md)

- Code · [`carry_return_stars.py`](../../carry_return_stars.py)
- Tests · [`test_carry_return_stars.py`](../../test_carry_return_stars.py)

## [Only record movements of a particle](../../carry-return-stills.md)

- Code · [`carry_return_histograms.py`](../../carry_return_histograms.py), [`carry_return_stills.py`](../../carry_return_stills.py)
- Tests · [`test_carry_return_histograms.py`](../../test_carry_return_histograms.py), [`test_carry_return_stills.py`](../../test_carry_return_stills.py)

## [A short packed return forces a long final deletion run](../../carry-return-streak.md)

- Code · [`carry_return_streak.py`](../../carry_return_streak.py)
- Tests · [`carry_return_streak_test.py`](../../carry_return_streak_test.py)

## [Independent sampling intervals for compressed histories](../../carry-return-strides.md)

- Code · [`carry_return_piecewise.py`](../../carry_return_piecewise.py), [`carry_return_strides.py`](../../carry_return_strides.py), [`local_history_words.py`](../../local_history_words.py)
- Tests · [`test_carry_return_piecewise.py`](../../test_carry_return_piecewise.py), [`test_carry_return_strides.py`](../../test_carry_return_strides.py)

## [Counting with individual gaps and a parity of ties](../../carry-return-ties.md)

- Code · [`carry_return_pattern_measure.cpp`](../../carry_return_pattern_measure.cpp), [`carry_return_ties.py`](../../carry_return_ties.py)
- Tests · [`test_carry_return_pattern_measure.py`](../../test_carry_return_pattern_measure.py), [`test_carry_return_ties.py`](../../test_carry_return_ties.py)

## [Detecting a missing colex correction from terminal bits](../../carry-return-trace.md)

- Code · [`carry_return_trace.py`](../../carry_return_trace.py)
- Tests · [`carry_return_trace_test.py`](../../carry_return_trace_test.py)

## [An arithmetic return by removing the first pile](../../carry-return-turn.md)

- Code · [`carry_return_turn.py`](../../carry_return_turn.py)
- Tests · [`carry_return_turn_test.py`](../../carry_return_turn_test.py)

## [Learning unions of translated phase rows](../../carry-return-union.md)

- Code · [`carry_return_basis.py`](../../carry_return_basis.py), [`carry_return_union.py`](../../carry_return_union.py)
- Tests · [`test_carry_return_basis.py`](../../test_carry_return_basis.py), [`test_carry_return_union.py`](../../test_carry_return_union.py)

## [Colex carries by the larger of two values](../../carry-return-values.md)

- Code · [`carry_return_values.py`](../../carry_return_values.py)
- Tests · [`carry_return_values_test.py`](../../carry_return_values_test.py)

## [A sampling-independent bit at maximum position](../../carry-return-wall-bit.md)

## [Assembling an ordinary sweep from all narrower walls](../../carry-return-walls.md)

- Code · [`carry_return_walls.py`](../../carry_return_walls.py)
- Tests · [`test_carry_return_walls.py`](../../test_carry_return_walls.py)

## [Phase diagrams with cancellation at equal times](../../carry-return-xor.md)

- Code · [`carry_return_xor.py`](../../carry_return_xor.py)
- Tests · [`test_carry_return_xor.py`](../../test_carry_return_xor.py)
