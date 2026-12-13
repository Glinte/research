# Original ledger and numbered experiments

[All topics](README.md) · [Guide](../README.md) · [Current results](../../counting-results.md)

## [Canonical Snaperz research ledger — consolidated after rounds 1–34](../../notes.md)

## [Round 35 — count marked intervals, and test their compilation](../../round35.md)

- Code · [`aggregate.py`](../../aggregate.py), [`benchmark.py`](../../benchmark.py), [`interval_reduction.py`](../../interval_reduction.py), [`symbolic.py`](../../symbolic.py)
- Tests · [`test_interval_reduction.py`](../../test_interval_reduction.py), [`test_symbolic.py`](../../test_symbolic.py)
- Data · [`round35-aggregate.jsonl`](../../results/round35-aggregate.jsonl), [`round35-bdd.jsonl`](../../results/round35-bdd.jsonl), [`round35-early-mask.jsonl`](../../results/round35-early-mask.jsonl)

## [Round 36 — arithmetic distance certificates](../../round36.md)

- Code · [`benchmark_distance.py`](../../benchmark_distance.py), [`distance_certificate.py`](../../distance_certificate.py), [`distance_diagram.py`](../../distance_diagram.py), [`distance_experiment.py`](../../distance_experiment.py)
- Tests · [`test_distance_diagram.py`](../../test_distance_diagram.py)
- Data · [`round36-L24.json`](../../certificates/round36-L24.json), [`round36-L24-certificate.jsonl`](../../results/round36-L24-certificate.jsonl), [`round36-distance.jsonl`](../../results/round36-distance.jsonl)

## [Round 37 — certificate-size claim](../../round37.md)

- Code · [`distance_experiment.py`](../../distance_experiment.py), [`modular_diagram.py`](../../modular_diagram.py), [`size_obstruction.py`](../../size_obstruction.py)
- Tests · [`test_modular_diagram.py`](../../test_modular_diagram.py)
- Data · [`round37-L14.json`](../../certificates/round37-L14.json), [`round37-L14-certificate.jsonl`](../../results/round37-L14-certificate.jsonl), [`round37-obstruction.json`](../../results/round37-obstruction.json)

## [Round 38 — exact synthesis and an all-length template obstruction](../../round38.md)

- Code · [`benchmark_templates.py`](../../benchmark_templates.py), [`distance_certificate.py`](../../distance_certificate.py), [`invariant_obstruction.py`](../../invariant_obstruction.py), [`refinement_experiment.py`](../../refinement_experiment.py), [`synthesis_experiment.py`](../../synthesis_experiment.py), [`template_synthesis.py`](../../template_synthesis.py)
- Tests · [`test_template_synthesis.py`](../../test_template_synthesis.py)
- Data · [`round38-L24-resynthesized.json`](../../certificates/round38-L24-resynthesized.json), [`round38-L6-synthesized.json`](../../certificates/round38-L6-synthesized.json), [`round38-L8-synthesized.json`](../../certificates/round38-L8-synthesized.json), [`round38-L24-resynthesized.jsonl`](../../results/round38-L24-resynthesized.jsonl), [`round38-L6-synthesized.jsonl`](../../results/round38-L6-synthesized.jsonl), [`round38-L8-synthesized.jsonl`](../../results/round38-L8-synthesized.jsonl), [`round38-invariants.jsonl`](../../results/round38-invariants.jsonl), [`round38-refinement.jsonl`](../../results/round38-refinement.jsonl), [`round38-synthesis.jsonl`](../../results/round38-synthesis.jsonl)

## [Round 39 — selective refinement improves construction, with a growing cost](../../round39.md)

- Code · [`benchmark_selective.py`](../../benchmark_selective.py), [`distance_certificate.py`](../../distance_certificate.py), [`modular_rank.py`](../../modular_rank.py), [`selective_refinement.py`](../../selective_refinement.py), [`window_refinement.py`](../../window_refinement.py)
- Tests · [`test_modular_rank.py`](../../test_modular_rank.py), [`test_selective_refinement.py`](../../test_selective_refinement.py), [`test_window_refinement.py`](../../test_window_refinement.py)
- Data · [`round39-L10.json`](../../certificates/round39-L10.json), [`round39-L12.json`](../../certificates/round39-L12.json), [`round39-L14.json`](../../certificates/round39-L14.json), [`round39-L6.json`](../../certificates/round39-L6.json), [`round39-L8.json`](../../certificates/round39-L8.json), [`round39-local.jsonl`](../../results/round39-local.jsonl), [`round39-modular.jsonl`](../../results/round39-modular.jsonl), [`round39-shortlist.jsonl`](../../results/round39-shortlist.jsonl), [`round39-validation.json`](../../results/round39-validation.json), [`round39-wide.jsonl`](../../results/round39-wide.jsonl), [`round39-windows.jsonl`](../../results/round39-windows.jsonl)

## [Round 40: testing interval-pairing applicability](../../round40.md)

- Code · [`interval_order.py`](../../interval_order.py)
- Tests · [`test_interval_order.py`](../../test_interval_order.py)
- Data · [`round40-interval-pieces.csv`](../../results/round40-interval-pieces.csv)

## [Round 41: abelian event-count applicability audit](../../round41.md)

- Tests · [`test_event_audit.py`](../../test_event_audit.py)
- Audit · [`event_audit.py`](../../event_audit.py)

## [Round 42: ordered execution grammars and short-itinerary separation](../../round42.md)

- Code · [`benchmark_execution.py`](../../benchmark_execution.py), [`execution_certificate.py`](../../execution_certificate.py), [`execution_constructor.py`](../../execution_constructor.py), [`execution_word.py`](../../execution_word.py), [`itinerary_obstruction.py`](../../itinerary_obstruction.py)
- Tests · [`test_execution_certificate.py`](../../test_execution_certificate.py), [`test_execution_constructor.py`](../../test_execution_constructor.py), [`test_execution_word.py`](../../test_execution_word.py), [`test_itinerary_obstruction.py`](../../test_itinerary_obstruction.py)
- Data · [`round42-L12.json`](../../certificates/round42-L12.json), [`round42-L13.json`](../../certificates/round42-L13.json), [`round42-L16.json`](../../certificates/round42-L16.json), [`round42-L17.json`](../../certificates/round42-L17.json), [`round42-L20.json`](../../certificates/round42-L20.json), [`round42-L8.json`](../../certificates/round42-L8.json), [`round42-L9.json`](../../certificates/round42-L9.json), [`round42-execution.jsonl`](../../results/round42-execution.jsonl), [`round42-itinerary.jsonl`](../../results/round42-itinerary.jsonl)

## [Round 43: one bounded attempt at a polynomial speedup](../../round43.md)

- Code · [`benchmark_guard_lookup.py`](../../benchmark_guard_lookup.py), [`execution_constructor.py`](../../execution_constructor.py), [`guard_index.py`](../../guard_index.py)
- Tests · [`test_execution_constructor.py`](../../test_execution_constructor.py), [`test_guard_index.py`](../../test_guard_index.py)
- Data · [`round43-guard-lookup.jsonl`](../../results/round43-guard-lookup.jsonl)

## [Round 44: reconstructing the length-69 phase-selection problem](../../round44.md)

- Code · [`phase69.cpp`](../../phase69.cpp), [`sixteen_section.py`](../../sixteen_section.py)
- Tests · [`test_cut_reflection.py`](../../test_cut_reflection.py), [`test_sixteen_section.py`](../../test_sixteen_section.py)
- Audit · [`phase69_audit.py`](../../phase69_audit.py)
- Data · [`round44-phase69.jsonl`](../../results/round44-phase69.jsonl), [`round44-phase69.summary.json`](../../results/round44-phase69.summary.json)

## [Round 45: what an infinite-family extension would require](../../round45.md)

## [Round 46: a uniform reflection cut and an extension attempt](../../round46.md)

- Code · [`bridge_extension.cpp`](../../bridge_extension.cpp), [`cut_reflection.py`](../../cut_reflection.py), [`prefix_certificate.py`](../../prefix_certificate.py)
- Tests · [`test_prefix_certificate.py`](../../test_prefix_certificate.py), [`test_transported_cut.py`](../../test_transported_cut.py)
- Audit · [`bridge_extension_audit.py`](../../bridge_extension_audit.py)
- Data · [`round46-bridge-high.jsonl`](../../results/round46-bridge-high.jsonl), [`round46-bridge-high.summary.json`](../../results/round46-bridge-high.summary.json), [`round46-bridge.jsonl`](../../results/round46-bridge.jsonl), [`round46-bridge.summary.json`](../../results/round46-bridge.summary.json), [`round46-prefix-certificates.json`](../../results/round46-prefix-certificates.json)

## [Round 47: a concrete next target — test a reduction to ARRIVAL](../../round47.md)

- Code · [`arrival_threshold.py`](../../arrival_threshold.py)
- Tests · [`test_arrival_threshold.py`](../../test_arrival_threshold.py)

## [Round 48: fixed-mass rotor gates and the reusable interface](../../round48.md)

- Code · [`rotor_pair.py`](../../rotor_pair.py), [`rotor_period.py`](../../rotor_period.py)
- Tests · [`test_rotor_pair.py`](../../test_rotor_pair.py), [`test_rotor_period.py`](../../test_rotor_period.py)
- Data · [`round48-rotor-audit.json`](../../results/round48-rotor-audit.json)

## [Round 49: a different ARRIVAL budget — bound treewidth](../../round49.md)

## [Round 50: testing shared registers for neighboring gates](../../round50.md)

- Code · [`rotor_clock_obstruction.py`](../../rotor_clock_obstruction.py), [`rotor_controller_filter.py`](../../rotor_controller_filter.py), [`rotor_controller_search.cpp`](../../rotor_controller_search.cpp), [`rotor_register.py`](../../rotor_register.py), [`rotor_shared_search.cpp`](../../rotor_shared_search.cpp)
- Tests · [`test_rotor_clock_obstruction.py`](../../test_rotor_clock_obstruction.py), [`test_rotor_controller_search.py`](../../test_rotor_controller_search.py), [`test_rotor_register.py`](../../test_rotor_register.py)
- Data · [`round50-clock-certificate.json`](../../results/round50-clock-certificate.json), [`round50-mod10-controller-search.json`](../../results/round50-mod10-controller-search.json), [`round50-one-auxiliary-search.json`](../../results/round50-one-auxiliary-search.json), [`round50-shared-wiring-search.json`](../../results/round50-shared-wiring-search.json)

## [Round 51: proposal — carry the gate schedule in token position](../../round51.md)

## [Round 52: test the token-position controller](../../round52.md)

- Code · [`rotor_position.py`](../../rotor_position.py), [`rotor_position_search.cpp`](../../rotor_position_search.cpp)
- Audit · [`audit_position_survivors.py`](../../audit_position_survivors.py)
- Data · [`round52-path-charge-certificate.json`](../../results/round52-path-charge-certificate.json), [`round52-position-replay.json`](../../results/round52-position-replay.json), [`round52-position-search.json`](../../results/round52-position-search.json)

## [Round 53: revisit whirling without repeating the old experiment](../../round53.md)

- Code · [`whirling_recognition.py`](../../whirling_recognition.py)
- Tests · [`test_whirling_recognition.py`](../../test_whirling_recognition.py)
- Data · [`round53-whirling-recognition.json`](../../results/round53-whirling-recognition.json)

## [Round 54: reconstruct the cap dynamics and prove equal-size cancellation](../../round54.md)

- Code · [`transposed_caps.py`](../../transposed_caps.py)
- Tests · [`test_transposed_caps.py`](../../test_transposed_caps.py)
- Audit · [`cap_audit.py`](../../cap_audit.py)
- Data · [`round54-boundary.json`](../../results/round54-boundary.json), [`round54-caps.json`](../../results/round54-caps.json)

## [Round 55: permanent-front positivity](../../round55.md)

- Code · [`contact_obstruction.py`](../../contact_obstruction.py)
- Tests · [`test_contact_obstruction.py`](../../test_contact_obstruction.py), [`test_transposed_caps.py`](../../test_transposed_caps.py)
- Data · [`round55-contacts.json`](../../results/round55-contacts.json)

## [Round 56: canonical three-cell boundary states](../../round56.md)

- Tests · [`test_contact_obstruction.py`](../../test_contact_obstruction.py), [`test_transposed_caps.py`](../../test_transposed_caps.py)
- Data · [`round56-ancestry.json`](../../results/round56-ancestry.json)

## [Playground: controlled changes to the canonical dynamics](../../exploratory-leads.md)

- Code · [`exploratory_leads.py`](../../exploratory_leads.py)
- Tests · [`test_exploratory_leads.py`](../../test_exploratory_leads.py)
- Audit · [`exploratory_leads_audit.py`](../../exploratory_leads_audit.py), [`padding_obstruction_audit.py`](../../padding_obstruction_audit.py)
- Data · [`exploratory-leads.jsonl`](../../results/exploratory-leads.jsonl), [`padding-obstruction.json`](../../results/padding-obstruction.json)
