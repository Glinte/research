# Lazy deletion streams: smaller storage, unresolved waiting times

The [lazy counter](lazy_deletion_code.py) computes the same complete period,
physical midpoint bit, and pulse count as the preceding
[deletion-code counter](deletion-code-counting.md). It evaluates only the
event coordinates requested by the outer counter. This removes most of the
eager code storage in the larger controls, but does **not** establish a
subexponential algorithm. Long waits for the first requested deletion remain.

There is also an exact composition law for driven queues. The implementation
tests it both at unforced balanced cuts and throughout driven queues. The
latter, more aggressive decomposition expands the stream graph to roughly
an orbit in a tested canonical example. A small description of one queue
operation does not yet give a small description of the complete computation.

## 1. Exact driven composition

For a Catalan state z and an arrival stream b_t in {0,1}, define

    z_0 = z,
    z_(t+1) = G(1^b_t || z_t).

Let Q_z(b) be its outgoing deletion stream, including subsequent unforced
deletions after the last arrival. When the process empties, the number of
outgoing events is the number of arrivals plus |z|. The empty state passes
every arrival through at the same physical time, so Q_empty is the identity.

For Catalan y and z, **the queue on y||z is the cascade of the queues on y
and z**:

    Q_(y||z) = Q_z composed with Q_y.                         (1)

This identity holds at every finite time, whether or not the complete
streams eventually terminate. To prove it, retain the evolving left queue
y_t. Prepend the external arrival to that queue. The balanced-prefix
coupling applies to `(1^b_t || y_t) || z_t`: a zero at the swept prefix's
end leaves an inert boundary, while a one is removed from the left queue
and prepended to the right queue. Consequently the left queue's outgoing
deletion is exactly the right queue's incoming arrival. Induction proves
the full state decomposition and every outgoing bit. An empty left or
right queue is covered by the same rule.

In particular,

    C(y||z) = Q_z(C(y))                                      (2)

whenever the concatenation is erodible. Its balanced prefix y is then
erodible too. The earlier insertion P is Q_(1). Formula (1) generalizes
that constructor to an implicit network of causal event processors; it
does not flatten a universal sweep-power operator.

Dynamic cuts are also exact. At physical time t, split the current queue
as y||z and retain only arrivals after t, with t subtracted from their
times. Apply (1) to that remaining stream and add t to the outgoing times.
The number of events still owed is conserved. A shielded intermediate
queue is retained with its state and phase until later arrivals release
it; it is not assigned an invalid finite erasure code.

## 2. Lazy evaluation and physical horizons

A stream node contains an already computed event prefix and either an
unevaluated process or a reference to another stream's suffix with an
integer time offset. Queries ask for an event index, optionally only
through a physical deadline. The evaluator can return either the known
event or a certificate that this event has not occurred through the
requested horizon. An already cached event may be returned even when
it lies beyond that deadline.

The horizon matters. To obtain the first output of Q_(1), an input stream
with no arrival at time one need only certify that absence: the queue
empties at time one and the remaining input events pass through unchanged.
An exact request for the next input deletion could unnecessarily force a
distant event. The test uses a valid root code and checks that this later
event has not been evaluated when the first output is returned.

Dependencies are interpreted on an explicit stack, tested through 2000
nested requests. Alias chains are compressed only when the entire aliased
suffix lies beyond the next node's explicit event prefix. This preserves
all event indices and time shifts, including events queried later.

Unforced eroders simulate only until the next deletion or a previously
constructed control state, then refer to the remaining stream. The default
does not retain every newly evaluated physical transition. An optional
ablation caches them all. The eager small-control constructor remains in
use, with its complete work and storage reported separately; laziness
does not make its construction free or give it a new complexity bound.

One additional exact shortcut handles a complete driver R^m. For m>=1,
U_m||1 lies m ordinary sweeps before R_(m+1), with no deletions during
those sweeps. The root-cone formula therefore gives

    P(R^m) = (2m) followed by (2m)+D_m,
    D_m = C(1^m).

D_m is taken from the already charged constructor. This shortcuts the
initial insertion without decoding the full canonical code.

All other jumps still need a proved reason: a known code and known
endpoint, or a repeated queue state actually discovered since the last
arrival. The latter certifies a zero-deletion cycle, since queue width
cannot increase without arrivals. It permits a query over the whole
current demand horizon and a cycle jump up to the next arrival. Stored
cycle histories are charged even while their generators are suspended.

## 3. Full-cost experiment

The [saved audit](results/lazy-deletion-counting.json) checks complete
periods, midpoint bits, and pulse counts against independent in-place
simulation for widths 1--36, 40, and 50. Five larger controls also compare
eager evaluation, balanced splitting of unforced eroders, and splitting
of all driven queues. All use the same proved prefix-cycle macros through
width eight. The following width-50 results include the auxiliary work
of constructing the small controls:

| Evaluator | Literal auxiliary sweeps | Literal auxiliary gates | Stream nodes created | Cached stream event coordinates | Seconds |
| --- | ---: | ---: | ---: | ---: | ---: |
| Eager codes | 439920 | 20733682 | — | — | 3.20 |
| Lazy codes | 441312 | 20767737 | 114 | 286 | 1.53 |
| Split unforced eroders | 413107 | 12902399 | 1984 | 735 | 2.22 |
| Split every driven queue | 533254 | 13595293 | 533486 | 244083 | 6.89 |

The physical period is 439822; all four outer counters take 32 actions.
The independent scalar counter takes 1.19 seconds for the complete count
in this run. These timings are finite implementation measurements, not
complexity estimates. The gate savings from balanced splitting do not
compensate for stream-processing overhead here.

The stream columns are **not total memory**. Every lazy variant additionally
retains 3183 known control-code states containing 85280 event coordinates,
1909 constructor edges, and the separately charged prefix catalogue.
Without dynamic splitting, the peak live cycle history is 1396 states
containing 36227 coordinates. All created stream nodes are deliberately
retained in the audit; the counts include unused and completed nodes.
Physical queue states, eroder keys, and event prefixes belong to those
nodes or separately reported caches. No bound polynomial in n follows
from these particular storage counts.

The width-eight catalogue additionally costs 24626 literal gates, and
the inverse universal-word constructor costs 1225 gates at width 50.
The reported auxiliary-sweep ledger includes the constructor's 1909
forward steps and 39886 forward gates. Requests, generator resumptions,
alias traversals, balance-coordinate inspections, event writes, transient
cycle histories, and clock segments are also reported. These ledgers
expose work hidden by an outer-action count; they are not a claim that
arbitrary-precision arithmetic or Python bookkeeping has unit cost.

The other controls show the same distinction between gate work and
runtime. At width 28, unforced splitting reduces literal auxiliary steps
from 7459 to 2569, but takes 0.019 seconds versus scalar simulation's 0.011.
At width 35 it reduces gates from 6458945 to 3156433, but takes 0.89 seconds
versus scalar simulation's 0.27. No tested larger control establishes a
runtime advantage over that baseline.

Exact, unlimited lookahead instead of bounded queries does not change
the default width-35 or width-50 auxiliary step counts. Caching all edges
reduces width-50 literal steps to 439882 but stores 439882 edges. Thus
neither ablation eliminates the near-period work.

## 4. The next target is a long waiting-time rule

In the default width-50 run, three unforced eroder jobs of widths 50, 42,
and 48 take respectively 293347, 71209, and 70737 literal sweeps before
their first deletion. Together these are 98.6% of all literal auxiliary
steps. The audit saves their exact starting states. Only a few event
coordinates are needed; producing those coordinates is expensive.

Unforced balanced splitting partly reduces the physical work. Applying
the same idea indiscriminately to driven queues instead creates 177329
splits and 533486 stream nodes. Equation (1) is useful exact algebra, but
raw expansion of this cascade is not the missing fast composition rule.

The next useful advance would compress repeated driven evolution or
compute long first-deletion times and endpoints without traversing them.
It must include construction, physical clocks, and the midpoint readout.
The saved long-wait states supply concrete canonical-derived controls
for that experiment. ML could propose symbolic identities on such jobs;
improved event prediction alone would not justify a counting shortcut.
Increasing the prefix catalogue, retaining more raw code events, or
expanding every balanced cut is not supported by this audit.

Two follow-ups narrow that target. The
[first-deletion compilation theorem](first-deletion-obstruction.md) embeds
an arbitrary powered sweep inside a known-time event endpoint, ruling
out small universal deterministic or spatial linear endpoint tables in
the current binary coordinates, even for inputs starting exactly in the
certified sixteen-zero section. Its finite-first-event promise is broader
than erodibility, so it does not settle these canonical-derived jobs.
The [root-restriction terminal counterexamples](root-terminal-observation.md)
do lie in the erodible domain with chi=eta=0: identical infinite terminal
histories can have different deletion endpoints, including inside the
sixteen-zero invariant suspension. An erodible input exactly at that
section has physical period 468 but terminal period 234. This last example
does not exhibit two simultaneously section-aligned inputs with the same
history. A jump rule must retain the state information needed to establish
its endpoint, or prove that its specific input class removes the ambiguity.

The [erodible event-selection theorem](erodible-event-obstruction.md)
also rules out a small deterministic one-way endpoint table on the
erodible joint-color domain, even with first-event time one or two.
This concerns selecting the clock at the right boundary: a supplied
clock or ordinary linear state storage escapes the short-event witness.
It does not show that the actual long waits require exponential
computation. The desired implicit clock-and-state evaluator remains open.

The [erodible spatial-rank extension](erodible-power-rank.md) also rules
out exact small matrix-product tables for ordinary powers on the
erodible joint-color domain. Root suffixes preserve erodibility and
give an exponential identity submatrix with every cross test valid.
This strengthens the restriction on compiled power tables; it does not
bound nonlinear evaluation or compute the saved long waits.

The [erodible event-rank theorem](erodible-event-rank.md) now extends the
linear-representation obstruction to first-event endpoints themselves,
even with the exact clock supplied. Every cross pair in its exponential
identity submatrix has c=chi=eta=0. This rules out a universal compact
exact aligned-binary event kernel; it does not establish that the actual
saved jobs realize the witness family or bound nonlinear evaluation.

The [endpoint-fibre reduction](event-fiber-counting.md) offers a different
counter interface: on terminal-one section inputs, a next-endpoint fibre
size supplies the entire return clock, and the weighted section cycle
supplies the midpoint bit. Its proposed universal small-bond binary
relation is now ruled out; direct fibre counting or a different
representation would be needed, as well as a bound on queries. A two-width refinement
batches whole positive/zero terminal-run pairs; width 50 still needs
143344 endpoint queries with that refinement. Its whole-gap
clock identity does not apply directly to the interior-phase jobs here.

The [inverse block experiment](inverse-silence-counting.md) tests a
different complete counter, using independent suffix cycles and recursive
inverse prefix-event queries. Its exact accounting identity shows that
literal sweeps plus reused cached clock equal the full period and midpoint
replay. Moving to smaller recursive states alone does not skip elapsed
time. The tested variants still lose to the scalar baseline; the audit
also saves the few canonical scalar fibres that dominate physical time.

This is a diagnosis and an exact composition implementation, not a general
lower bound. A better implicit circuit, a new time-jump identity, or a
different invariant language remains open. No exponential lower bound on
the canonical period is assumed.

```sh
python -m unittest test_lazy_deletion_code test_deletion_code_counter
python lazy_deletion_audit.py results/lazy-deletion-counting.json
```

Fifteen tests jointly cover physical composition, finite-horizon requests,
alias shifts, deep dependencies, shielded internal queues and discovered
cycles, complete counts and midpoint bits, the existing prefix-cycle
theorem, and budget failures. A budget failure gives no counting or
termination conclusion.

## 5. Canonical origin does not imply a canonical auxiliary cycle

The [job-scope audit](deletion_job_scope.py) replays the three dominant
width-50 jobs as ordinary closed systems at their own widths. It also
drains each under G and independently counts its cycle with the certified
F_(31,435) return family. The complete-period agreement is checked, not
inferred from a short observed prefix.

| Auxiliary width | First deletion wait | Ordinary period | Maximum head over the full cycle | On the same-width root cycle? | Erasure time |
| --- | ---: | ---: | ---: | --- | ---: |
| 50 | 293,347 | 439,822 | 50 | Yes | 366,482 |
| 42 | 71,209 | 228,794 | 28 | No | 73,100 |
| 48 | 70,737 | 540,550 | 32 | No | 70,968 |

The maximum-head checks prove the two negative membership claims: a
width-n root has head n, and the audit traverses the entire primitive
cycle. All three inputs are erodible, have chi=eta=0, and lie in the
sixteen-zero suspension. Their primitive terminal periods equal their
full state periods; no terminal alias is claimed on these three cycles.

The independent return laps have respectively 936, 487, and 1,150 section
steps, with total physical durations agreeing with the table. All forward
ordinary, erasure, normalization, and return-family work is recorded in
[the saved result](results/deletion-job-scope.json). The physical-lap audit
takes 1,209,166 sweeps and the erasure audit another 510,550. It also stores
the supplied terminal words to check their periods. This is a diagnosis
of the required input class, not a cheaper evaluator.

The two noncanonical waits total 141,946 sweeps, about 32.2% of the lazy
counter's 441,312 auxiliary sweeps. A first-deletion rule valid only for
canonical cycles at its input width would therefore leave substantial
work uncovered. Canonical origin at parent width 50 is a different
promise from canonical membership at widths 42 or 48.

Any learning or symbolic-rule experiment for this evaluator should sample
its actual auxiliary jobs and preserve their parent/driver context. A
root-cycle-only training domain would omit these inputs. The exact
[root-restriction counterexamples](root-terminal-observation.md) also show
that the existing colors and erodibility do not make terminal history
alone sufficient on the larger domain. A narrower sufficient description
of the actual jobs remains to be proved.

```sh
python deletion_job_scope.py results/deletion-job-scope.json
python -m unittest test_deletion_job_scope
```
