# Round 43: one bounded attempt at a polynomial speedup

The user explicitly relaxed the objective to include a polynomial-factor
improvement over direct simulation and authorized one bounded attempt.
The Round-42 grammar lower bound remains in force; it does not exclude
such an improvement.

**Result:** indexing speeds up the existing grammar constructor, but the
complete indexed counter is still 88–241 times slower than streaming scalar
simulation on the cases it finishes. Reuse at different starting states
covers blocks of only 1–4 sweeps. This attempt provides no evidence of a
polynomial-factor improvement to exact counting. The fixed run is complete;
no budgets were increased and no second tuning round was undertaken.

## Fixed implementation and experiment

Retain the exact Round-42 constructor and add an optional `--lookup indexed`
mode. Short words use coordinate bitsets: bit j is set precisely when box j
allows the queried coordinate value. Intersecting all coordinates gives the
matching boxes; the highest set bit selects the newest one, exactly matching
the existing reverse-order scan. Fully unconstrained coordinates have a
separate wildcard mask. A fixed aggregate-width heuristic reorders probes
at powers of two in the number of entries, without changing lookup results.

Words of at least 2n-3 sweeps have only one valid Catalan input by the
Round-42 separation theorem. These levels use an ordinary dictionary keyed
by the starting state. The constructor starts at the root and all exact
sweeps preserve the Catalan domain, so that theorem applies to every lookup.
The full guard is still checked for any returned candidate.

No cache policy, word decomposition, observer, or stopping rule is changed.
The linear mode remains available as the historical default. Correctness
tests require both modes to produce identical certificate DAGs, literal
work, and hit counts on the same inputs.

Index operations on Python integers are not constant time. For m boxes at
one short-word level, insertion makes at most n(n+1) bitset updates; a query
uses at most n coordinate probes, each operating on up to m bits. Storage
is at most O(n^2 m) bits, excluding Python overhead. Metrics include posting
updates, coordinate probes, logical posting bits, exact-state entries, and
process peak RSS. These are practical indexing bounds, not a proof of a
polynomial improvement to total counting time.

The cases fixed before the run are even lengths 16,24,32,40 and odd controls
25,41. Run linear, indexed, and streaming scalar counters three times each in
fresh subprocesses, rotating method order. Each trial has a 5-second internal
time budget, a 7-second external timeout, and a 1-GiB address-space limit.
Both grammar modes use 30,000 rules, 100,000 build requests, 5,000,000 full
guard checks, and 1,000,000 observer entries as caps. Index maintenance is
included in the time and memory budgets; guard-check counts alone do not
represent total lookup work.

The scalar baseline keeps one mutable state and counts a root lap. It replays
half a lap when needed for the midpoint, so all methods return period,
epsilon, and physical pulses. It has O(n) state storage and does not build
an orbit list. Each algorithm is timed after import but through completion;
grammar times include independent certificate reloading and verification.
Successful answers must agree across methods and trials.

Record hits by word length, separating reuse at the original starting state
from reuse at another state. These are construction-work counters over all
doubled horizons, not a disjoint accounting of first-lap coverage. Literal
sweeps and total runtime include any horizon overshoot. A reduced guard count
alone is not a successful polynomial-speedup result.

## Fixed-run results

The raw [54 trials and environment record](results/round43-guard-lookup.jsonl)
were produced from implementation commit `f5db8e0`, using Python 3.14.7 on
Linux. The table reports median complete algorithm times in seconds,
excluding process startup and imports. Every successful answer agrees across
methods and trials; the period column comes from the successful scalar runs.

| n | Period | Linear grammar | Indexed grammar | Streaming scalar |
| --- | ---: | ---: | ---: | ---: |
| 16 | 466 | 0.1123 | 0.0521 | 0.000592 |
| 24 | 942 | 0.7094 | 0.2351 | 0.001706 |
| 32 | 6,590 | Time limit | 2.7563 | 0.014945 |
| 40 | 21,606 | Time limit | Rule/time limits | 0.064260 |
| 25 | 3,753 | Time limit | 1.0988 | 0.004561 |
| 41 | 382,552 | Time limit | Time limit | 1.223640 |

Each numeric entry represents three successful trials. Each linear failure
is three internal time limits. Indexed n=40 hits the rule cap twice and the
internal time limit once; indexed n=41 hits the internal time limit three
times. The rule cap is checked after insertion, so the two rule-limit runs
report 30,001 constructed rules. These stopping times are censored and are
not complete runtimes. No external timeout or memory-limit failure occurred.

Where both grammar modes finish, indexing improves the median time by 2.15x
at n=16 and 3.02x at n=24. It also finishes n=32 and n=25 within the fixed
budget. Full guard checks fall from 66,723 to 195 at n=16, and from 511,808
to 201 at n=24, without changing the constructed computation. This confirms
that the index removes the intended scan bottleneck.

The comparison against streaming scalar simulation remains unfavorable:
indexed counting is 88x, 138x, 184x, and 241x slower at n=16,24,32,25,
respectively. Independent certificate reloading and verification alone take
20–51 times the corresponding total scalar time. At n=32 the index also
performs 4,943,715 posting updates and 274,971 coordinate probes; its process
peaks at about 136 MiB. Reducing the number of full guard checks does not
remove index maintenance, grammar construction, or verification costs.

## Does useful block length grow?

The following counters are identical across all three successful indexed
trials at each length. A different-state hit means the cached word is applied
at a state other than the one where that word was first constructed. Its
mean length is `different_reused_sweeps / different_state_hits`.

| n | Literal sweeps / period | Different-state hits | Mean reused sweeps | Maximum reused sweeps |
| --- | ---: | ---: | ---: | ---: |
| 16 | 234 / 466 = 0.502 | 163 | 1.423 | 4 |
| 24 | 776 / 942 = 0.824 | 150 | 1.107 | 4 |
| 32 | 5,602 / 6,590 = 0.850 | 870 | 1.287 | 4 |
| 25 | 3,235 / 3,753 = 0.862 | 477 | 1.111 | 4 |

The literal/period ratio describes total construction work relative to one
period. It is not the fraction of the first lap simulated: the doubling
constructor may overshoot that lap. Likewise, the hit counters include work
across construction horizons, not disjoint coverage of one return word.
Incomplete n=40 and n=41 counters are retained in the raw data but excluded
from this table.

The surviving different-state matches are short and their mean length does
not grow across these cases. Fewer literal sweeps do not yield a faster full
counter here. The Round-42 lower bound still leaves theoretical room for a
polynomial gain, but neither the reuse measurements nor total runtime
supports that gain for this constructor.

Stop this attempt here. Keep indexed lookup opt-in and retain the streaming
counter as a fair baseline for future algorithms. Reopening word reuse would
require a new argument for growing useful block lengths and affordable
construction and verification; another lookup optimization alone does not
address the measured failure.

## Validation and reproduction

The full suite passes: **409 tests**, including 54 new tests. New checks cover
random overlapping guard boxes and exhaustive small-domain queries,
identical linear/indexed certificate DAGs and work counters through n=18
and at n=20, resource limits, and agreement of streaming counts with the
independent orbit-list reference through n=24.

```sh
UV_CACHE_DIR=/tmp/snaperz-uv-cache uv run pytest -q -W error
UV_CACHE_DIR=/tmp/snaperz-uv-cache uv run python benchmark_guard_lookup.py
```

The benchmark defaults encode the fixed cases, repetitions, and budgets
above. Raw records include algorithm time, process wall time, peak RSS,
resource-limit status, and construction/reuse counters. Run the indexed
constructor directly with:

```sh
uv run python execution_constructor.py 24 --lookup indexed --certificate /tmp/return24.json
```
