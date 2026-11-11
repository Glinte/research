# Recognizing silent waves at every phase and using exact power kernels

The known [cap-four waves](bounded-four-waves.md) can now be recognized
at **any phase** in linear coordinate work. This extends the previous
phase-zero product recognizer. No orbit catalogue or period-length phase
search is needed. Together with the primitive silent three-cycles, it
gives an exact recognizer and power operation for arbitrary concatenations
of the two families, including all initial balanced-prefix marker events.

The same recognition can separate a known silent prefix from an arbitrary
Catalan suffix. This is implemented inside the recursive profile counter
and changes which recursive computations are performed by constructing
those prefix powers directly.

**Measured outcome:** the new kernels do not improve the hard canonical
counter workloads. The three saved hard erasure jobs save only 215 of
479,610 scalar sweeps, while selected work increases from 58,906,834 to
62,260,912 operations. No recognized silent-prefix kernel occurs in those
jobs; their matches are only the small erodible tail cases. Both width-69
counters still hit the record cap. Retain the exact power tool, but do
not continue optimizing its integration as the main counting direction.

## 1. Recovering a wave phase without enumerating phases

Let a candidate wave have width n=k+1, k>=4, and period p=3k-5. Its last
coordinate must be zero. Write X for its first k coordinates, and let
B_s be the known primitive silent three-cycle block of width k at phase
s modulo three. The established wave formula has three cases.

During the outward part, 0<=t<=k-3,

    X = B_(t-1)[:t+1] || B_t[t+1:].                       (1)

At the turning point t=k-2,

    X = B_(k-3) + e_(k-1).                               (2)

During the return, k-1<=t<p,

    X = B_(t-1) + e_floor((p-t)/2).                       (3)

For each of the three backgrounds B_s, scan its difference from X.
If there is exactly one difference and it is an added unit at j, case
(2) is tested directly. Case (3) has at most two candidate times:

    t in {p-2j, p-2j-1},
    k-1<=t<p,        t-1=s modulo three.                  (4)

For case (1), let P be the length of the longest prefix of X agreeing
with B_s. Let Q be the smallest starting index of a suffix agreeing
with B_(s+1). A split at l is valid precisely when

    max(1,Q)<=l<=min(k-2,P),        l=s+2 modulo three.     (5)

The interval and its first member of the required residue class are
computed directly. If one exists, t=l-1 is the wave phase. Every positive
answer satisfies an exact displayed wave formula. Conversely, those
formulas exhaust all wave phases, so no wave is missed. The known
primitive period guarantees that the recovered phase is unique modulo p.

Three background constructions and a constant number of linear scans
give O(n) coordinate work. Neither p candidate states nor their O(n)
descriptions are enumerated. The integer arithmetic on indices is
separate from the coordinate-work statement.

[wave_phase](silent_prefix_kernels.py) implements these tests. It returns
`None` on a nonmatching word rather than assigning a fitted phase.

## 2. Recovering the silent block boundaries

The [contact-product theorem](contact-product-lattices.md) proves that
both primitive silent three-cycle blocks and cap-four waves have no
proper balanced prefix except possibly the one-cell prefix. Thus their
endpoint is the first balanced cut of length at least three. Each block
in fact has width at least four.

Scan to that cut and test the whole candidate block against the three-
cycle formulas and then the wave recognizer. Continue after each successful
block. This finds exactly the maximal prefix that is a concatenation of
these known families. A final failed scan reads at most the remaining
suffix. All successful block scans have disjoint coordinate ranges.
The total coordinate work is therefore O(n).

The implementation first uses the known three-cell color chi=1 as a
necessary condition for either silent family. Both families have that
color at their initial phase, and its established sweep invariance gives
the condition at every phase; it can also be checked from their explicit
formulas. This is only an early rejection test. A positive recognition
always includes a complete block-shape check.

Recognition failure does not prove that the input has no silent prefix.
Other silent block families are not covered. The returned prefix is a
certified witness, not necessarily the longest shielded prefix or the
entire erasure core.

## 3. Exact powers and all marker events

For a recognized concatenation of silent blocks, each factor evolves
independently. The endpoint at any supplied nonnegative time T follows
from the explicit three-cycle and wave formulas. Its primitive ordinary
period is the least common multiple of the factors' primitive periods.
Its terminal-one count is zero.

The contact lemmas determine all initial balanced-prefix markers too.
A complete-block boundary is permanently shielded, so its marker has
no deletion events. The only other initial contact in a block is its
first cut, when the block begins with one. This prefix consists of the
preceding silent blocks followed by a singleton. It loses that singleton
at time one and then remains shielded. Its event list is `(1,)` if T>=1,
and empty if T=0. There are no other initial marker labels.

A primitive three-cycle block begins with one exactly in phase one.
In a wave's primitive phase interval, its head is one exactly at phases
t=2 modulo three. The ordinary background head is (2,1,3)_(t-1); the
only head perturbation is at the final phase, where it becomes four.
This also identifies the wave's first-cut contact word as

    (001)^(n-3) 0,                                       (6)

with the phase-zero convention of (1)--(3).

Consequently all marker lists are constructed in O(n) coordinate work,
independent of the magnitude of T. The clock reductions and LCM arithmetic
have costs depending on their integer bit lengths. No unit-cost claim
is made for an unbounded supplied clock.

[known_silent_power](silent_prefix_kernels.py) accepts an explicit word,
discovers its block boundaries and phases, and returns the endpoint,
primitive period, elapsed time, terminal count and every initial marker
event list. It performs no literal sweeps. It returns `None` when the
whole word is not recognized; this is not a conclusion about its actual
ordinary period or whether it is silent.

This covers arbitrary phases of the known silent product families whose
periods can be large. They are nonerodible, so this is a restricted exact
power algorithm, not a canonical pulse counter.

On that recognized class the complete computation takes polynomial bit
time in n+log(T+1), including recognition and the primitive period. There
are at most n/4 factors, each factor period is at most 3n, and the bit
length of their LCM is at most the sum of their period bit lengths,
which is O(n). The modular reductions, LCM arithmetic, endpoint and
event-list construction therefore all have polynomial bit cost. The
input need not arrive with its decomposition or phases supplied.

## 4. Factoring a known prefix from an arbitrary suffix

If x=u||z and u is a recognized silent prefix of width c, then

    A^T x = (A^T u) || (A^T z).                          (7)

The full terminal count is the suffix's count, unless the suffix is
empty, in which case it is zero. Markers inside u have the event lists
just described. Each initial balanced marker of z becomes a full-state
marker by adding c to its label, with the same deletion times. The
boundary stays fixed because u is silent throughout its ordinary cycle.

This gives one shorter-width power query on z and a linear-work exact
prefix construction. If z is empty, no recursive query is needed.
For an erasure-code request on x, u is already a sufficient nonerasure
certificate: the engine can return its width as a shield witness without
waiting for a repeated erasure state.

The implementation also recognizes the finite erodible tails from the
cap-three classification, of widths at most five and periods at most
five. Their endpoints and terminal sums come from the certified finite
cycle tables. Their balanced-prefix event lists use the contact-marker
recurrence. At most k*p ticks are inspected for a marker of length k,
since each proper contact occurs on every cycle. No unknown period or
precomputed hard deletion code is supplied by this table.

[AnalyticProfileEngine](analytic_profiles.py) uses these positive
recognitions before falling back to the existing recursive profile
engine. Recognition, failed probes, cache guards, endpoint construction,
marker handling and shorter queries are all charged. The original
canonical macro schedule is retained at the outer level, so a new
unproved shortcut cannot skip the root return. Caps return no guessed
period, and transient record/depth accounting is released on failure.

## 5. Matched audit

Six new tests pass; 31 pass with the profile, bounded-three, wave and
contact-product suites. The [audit](analytic_profile_audit.py) reuses
the previous profile audit's exact cases, caps and independent scalar
references, substituting only the engine and counter. It restores those
bindings afterward and records both the harness and new source hashes.

Per cut policy it checks every one of the 2,055 states through width
eight: 870 complete erasure codes, 1,185 shield certificates and 8,220
ordinary powers at horizons 0,1,7,31. Every endpoint, terminal sum and
marker event list agrees with the reference. All 33 completed canonical
controls agree with saved fixtures and fresh scalar laps. Both width-69
controls remain capped. All three saved hard codes complete exactly.

The separate recognizer checks every one of 14,352 wave phases through
width 100 against literal sweeps, and checks rejection/recognition on
all 6,917 Catalan states through width nine. A width-673 product has
primitive period 1,003,000; its power at T=10^50+13 is verified using
literal remainders on the two independent factors. A width-10,000,
arbitrary-phase product has primitive period 58,915,244,968 and is
powered at T=10^100+17 without a literal sweep. That latter endpoint
uses the previously proved closed formulas rather than a literal replay
of the enormous interval.

The three prior huge-power controls at clock 10^50+13 now use zero
literal sweeps, compared with 12,14,10 in the baseline. These positive
restricted examples do not predict behavior on the hard canonical jobs.

| Canonical input | Status | Baseline sweeps | Kernel sweeps | Baseline selected work | Kernel selected work |
|---|---|---:|---:|---:|---:|
| 25, largest cut | complete | 2,399 | 2,226 | 99,806 | 101,427 |
| 35, largest cut | complete | 217,665 | 215,389 | 15,533,493 | 16,649,718 |
| 50, largest cut | complete | 471,400 | 470,363 | 55,468,332 | 58,701,650 |
| 50, near-half cut | complete | 427,017 | 426,945 | 52,564,732 | 55,542,797 |

At width 69 the largest-cut run stops at completed outer clock 68 and
the near-half run at 439,841, both at the 200,000 record-reference cap.
Their selected work is 247,916,528 and 266,237,108 respectively. The
partial sweep counts are 1,843,803 and 1,536,626; those are not completed
period computations and should not be compared as equivalent workloads
to differently interrupted baseline runs.

| Hard source width | Erasure time | Baseline sweeps | Kernel sweeps | Baseline selected work | Kernel selected work |
|---:|---:|---:|---:|---:|---:|
| 50 | 366,482 | 353,054 | 352,969 | 46,282,657 | 48,823,159 |
| 42 | 73,100 | 64,232 | 64,161 | 6,377,937 | 6,786,846 |
| 48 | 70,968 | 62,324 | 62,265 | 6,246,240 | 6,650,907 |

The hard codes save 215 sweeps but only 236 local gates in total.
Their 92 analytic power answers and twelve analytic code answers are
all tiny tail cases: the ledger has no recognized silent-block use.
Failed silent/wave probes still incur their recorded costs. This
explains why the exact new prefix kernel gives no practical improvement
on those saved hard computations. No broader conclusion about other
analytic kernels is warranted.

The matched audit's independent references use 1,689,559 sweeps and
55,861,025 gates. Wave-phase verification adds 14,352 sweeps and 960,288
gates; the long product's independent factor remainders add 738 sweeps
and 247,955 gates. Fourteen implementation/harness hashes and three
fixture hashes match the saved [artifact](results/analytic-profiles.json).
Selected operations and record caps are not complete bit-work or
resident-memory bounds. Wall times are single-run diagnostics, with
baseline times coming from an earlier run.

## 6. Research decision

Keep the all-phase recognizer and the exact power operation as tools.
Close this known-family integration as a canonical speedup attempt.
The current evidence does not justify cache tuning, higher caps, or
adding more unrelated fixed families without first checking their
occurrence in expensive subqueries.

The next constructive target should come from the costly erasure/code
and power requests that actually occur in the three hard jobs. A useful
new transformation must shorten those requests and preserve endpoint,
clock and terminal parity, with recognition and construction included.
The general contact conjecture and the original subexponential counting
objective remain open.

```sh
python -m unittest test_analytic_profiles test_erasure_profiles test_bounded_three test_bounded_four_wave test_contact_product_lattice
python -u analytic_profile_audit.py results/analytic-profiles.json
```
