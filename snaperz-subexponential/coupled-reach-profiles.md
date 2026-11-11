# First-reaching observations through coupled forest powers

This construction carries exact first-reaching times through the existing
[coupled profile engine](coupled-profile-counter.md). It retains the
endpoint, elapsed clock, terminal-one count and every initial balanced
prefix's deletion history. The [finite vacuum guard](reach-guard-profiles.md)
can therefore use the coupled engine for its smaller queries. No contact
clock or future boundary schedule is supplied as an oracle.

The new observation alone adds no sweeps or child power queries. It does
add paid work and storage. Guard-enabled computation may change the
schedule and must be measured separately. Neither construction proves a
subexponential bound.

Implementation: [coupled_reach_profiles.py](coupled_reach_profiles.py).
Verification: [tests](test_coupled_reach_profiles.py),
[audit](coupled_reach_audit.py),
[machine-readable results](results/coupled-reach-profiles.json).

## 1. An idempotent observation avoids ownership tracking

For a nonnegative word x, let r(x) be its rightmost occupied position,
numbered from one; put r(empty)=0. For a supplied horizon H, define

    Q_j(x,H) = min {0 <= t <= H : r(A^t x) >= j},

with infinity for an empty set. The compact envelope records r(x) and
the finite positive first times for consecutive newly reached positions.
All positions at or before r(x) have first time zero.

The earlier terminal count needs a unique owner: the last forest tree
owns a terminal interval until an edit transfers ownership. First-reaching
times have a different composition rule. Any occupied cell at position p
and time t certifies Q_j <= t for every j <= p. Repeating an observation
does not change a minimum. Thus all trees can contribute overlapping
intervals, with no need to identify the rightmost tree at every edit.

Deferred components can be materialized out of temporal order. Ordinary
chronological envelope concatenation would consequently be wrong here.
Instead allocate n+1 slots, seed the initial event (r(x),0), and keep the
smallest reported time at each exact position. At the end, take suffix
minima over the positions. This gives all Q_j, provided reported events
are sound and cover every first global reach. The next two sections prove
those properties for the reset transformation.

## 2. Materialization and tree births

Recall the exact deficit decomposition

    y = y_0 || 0 || y_1 || ... || 0 || y_d,

where every y_i is a Catalan word, possibly empty. Give each dated tree
its physical starting offset o, in addition to its stored state and birth
time s. Between boundary edits, its evolution is the ordinary smaller
power. Grafts and detachments preserve the physical span of their operands;
untouched trees keep their offsets. Only replacement trees need new offsets.

When a tree is materialized at time t, its already-required child query
returns first times q_j for levels beyond the stored state's support.
Report the events

    (o+j, s+q_j),  j > r(stored state).

Every such event has positive child time. It belongs to an actual state
after one or more sweeps, so it is sound. Updating the stored state and
date permits the same rule at its next materialization.

There is a birth-time subtlety. A boundary graft or detachment creates an
intermediate word before the following sweep. Its support at time s need
not be the actual support at global time s. Do not record that virtual
birth support as an observation.

Omitting it is sufficient with one explicit exception:

* A graft with a nonempty operand inherits its rightmost occupied position
  from that operand. The operands were materialized before the graft, so
  that position was already reached in an actual earlier state.
* A detachment removes a root and leaves other physical positions in
  place. Every child's birth support is likewise inherited from the
  consumed tree.
* Grafting two empty trees creates a singleton at the first tree's
  position. Its ordinary sweep fixes it. Record this new occupied position
  at time s+1, after the actual sweep, rather than at virtual time s.

These statements include trailing empty components and intervals in which
the entire suffix is empty. Initially, every tree's support is covered by
the single global event (r(x),0).

For completeness, take the earliest actual time a global level j is
reached in the suffix. If it is a fresh singleton, the explicit birth
event records it. Otherwise, locate the dated tree interval containing
that event. If j exceeds the tree's birth support, its child envelope
records the first such time. If j does not, inheritance shows that j had
already been reached, contradicting that it is a new global first reach.
Applying the same argument at later materializations covers the whole
interval. Deferred reporting order and duplicate records are harmless
because the ledger takes minima.

## 3. The prefix needs only its initial kernel interval

Let b be the prefix width. If r(x) >= b initially, all prefix levels have
already been reached at time zero; no prefix observations are needed.

Otherwise the entire suffix is initially empty. Inspect the already
compiled endpoint states of the first safe prefix-kernel interval and
report their supports, stopping as soon as position b is reached. This
inspection performs no new sweeps.

If the interval emits a unit, the emitting boundary input was at least
two. After removing the emitted unit its final prefix coordinate remains
positive, so b has been reached. If the first interval instead ends at
a pending pull, the pull leaves prefix terminal value 1+c, where c is
the computed suffix payload. Record b at that pull's actual sweep time.
All later prefix observations concern already reached levels and cannot
improve their first times.

A quiet kernel cycle is inspected at most once, even for a huge supplied
horizon. If the horizon ends before the first pull, inspect only that
initial partial interval. Thus this observer does not construct a
prefix-width by kernel-size table for every return. It inspects at most
the initial compiled interval, or one quiet cycle.

Together with the suffix proof, this proves exactness of the ledger for
every Catalan source and finite supplied horizon, at every legal reset cut.

## 4. Other profile shortcuts and finite guards

For a permanent floor split, the last nonempty factor contains the global
rightmost occupied cell. Its smaller reach envelope supplies the whole
observation after the known offset shift. The leading factor's padding
is permanently empty, so offsets use its physical, unpadded width.

For an already certified periodic prefix, inspect at most one stored
cycle of phases. For a repeated whole endpoint block, later complete
laps cannot discover a level absent from the first lap. The existing
endpoint loop shortcut therefore retains its first-reaching envelope.

All ordinary profiles, kernel tables, live trees and reach ledgers use
the same outer caps. A reset ledger holds n+1 charged slots and releases
them on success or interruption. Construction-time failures before the
forest object is returned also release the ledger. Mandatory kernel
cleanup is charged after a cap as in the preceding engine.

The finite guard has two entry points. Ordinary macro construction keeps
the earlier zero-cut rule. Native whole-floor powers bypass macro
construction, so the guarded variant also tries the rule before a native
coupled power. To avoid unbounded same-width tail recursion on a huge
supplied horizon, this entry point tries at most one guard, then computes
its remainder with the existing coupled path. Earlier periodic-prefix
certificates keep priority. All failed probes and remainder computations
are charged. Nested guard attempts during guard construction remain an
explicit optional policy, disabled by default.

## 5. Cost and scope

Consider a fixed reset construction before a cap. Its child power requests,
kernel sweeps, grafts, detachments and materialization times are unchanged
by the observer. Additional direct work consists of:

* O(n) ledger initialization and suffix minima;
* one offset per initial or replacement tree;
* one event per newly reached level in each materialized child envelope;
* support scans of the first kernel interval, at most b coordinates per
  inspected state;
* the original profile machinery's paid envelope composition and storage.

The same property holds recursively for the observer-only engine: its
control decisions use exactly the earlier endpoint/profile data. A cap
may nevertheless occur sooner because metadata consumes work and space.
These are defined operation and record counts, not full bit complexity
or resident-memory bounds. Each event retained for a reset horizon H uses
O(log(H+2)) bits for its time; this does not bound all internal clocks of
other profile constructions. Neither the number of child queries nor the
number of returns is bounded subexponentially.

The min-ledger argument is a useful reusable observation principle: an
existential event can be collected from overlapping component histories
when edit births either inherit its witnesses or explicitly report their
new witnesses. Additive visit counts do not have that property.

## 6. Complete-cost audit

All 29 tests in the new suite and the four directly related suites pass.
The audit verifies 27 source hashes and three fixture hashes. Each fresh
engine uses the same caps: 2,000,000 combined sweeps, 300,000,000 selected
operations and 200,000 retained/live record references. Mandatory cleanup
can add selected operations after an operation-cap interruption.

Small controls force coupling from width six and horizon one, disable the
preceding periodic-prefix compiler, and force guards from width four and
horizon two. For both cut policies, all 2,055 states through width eight
give 8,220 exact full profiles, 870 complete erasure codes and 1,185 shield
certificates. A separate 18,459 direct reset queries use every Catalan
source through width eight, cuts {1, floor(n/2), n-1}, and horizons 1,7,31.
Those comparisons exercise empty suffixes, tree births, out-of-order
materialization, every reach level and terminal counts.

The nineteen saved cold powers are freshly evaluated three ways:

| Variant | Selected operations | Gates | Combined sweeps |
| --- | ---: | ---: | ---: |
| Existing coupled engine | 723,072 | 104,864 | 10,087 |
| Coupled reach observer | 769,131 | 104,864 | 10,087 |
| Observer with finite guards | 907,320 | 128,325 | 10,670 |

The observer preserves every controller block, pull, arrival and deferred
power request on these controls. Its selected-work overhead is 6.37%.
Guards improve neither selected operations nor gates on any individual
control. This comparison retains the earlier floor and periodic-prefix
shortcuts, closing the confounding issue in the preceding guard audit.

The complete-counter comparison uses the 35 existing width/cut attempts
for each variant. Both reproduce all 33 completed periods, terminal-visit
counts, parity bits and pulse counts. The large completed controls are:

| Width / cut policy | Existing coupled operations | Observer operations | Guarded operations |
| --- | ---: | ---: | ---: |
| 35 / largest | 16,016,503 | 18,746,359 | 22,965,079 |
| 50 / largest | 37,676,346 | 41,444,823 | 66,610,116 |
| 50 / balanced | 34,366,371 | 37,664,213 | 58,687,133 |

For every completed observer-only counter, gates and combined sweeps are
identical to the previous coupled engine. At width 50, guarded gates rise
from 8,086,679 to 10,664,557 under the largest cut, and from 7,377,179 to
9,582,006 under the balanced cut. Width 35 has a small gate reduction,
3,343,264 to 3,244,643, but a 43.38% selected-work increase.

All four width-69 attempts remain incomplete. With largest cuts, the
observer reaches the shared record cap and the guard variant reaches the
shared sweep cap, both at completed outer clock 68. With balanced cuts,
the observer reaches its operation cap and the guard variant its shared
sweep cap, both at completed outer clock 439,841. Independent replay
verifies each last completed state. Lower totals for a capped internal
calculation are not evidence of a cheaper completed answer.

The three hard deletion-code controls all finish with every initial
marker's history verified independently. Their total costs are:

| Variant | Selected operations | Gates |
| --- | ---: | ---: |
| Existing coupled engine | 39,850,902 | 8,213,913 |
| Coupled reach observer | 43,708,355 | 8,213,913 |
| Observer with finite guards | 71,614,762 | 11,166,331 |

The full-counter and code baseline is source-hash-verified historical
evidence; those original engines are not rerun in the canonical loop.
All new completed outputs are independently replayed. Audit reference
work totals 5,594,773 scalar sweeps, 223,582,992 local gates and 2,719,048
support-coordinate inspections, separately from construction work.

## 7. Stopping policy, huge horizons, and research decision

Two saved width-22 completions reach position 19 at times 174 and 155.
The direct stopping evaluator costs 20,708 and 18,449 selected operations,
respectively. Constructing a whole 435-sweep coupled power, reading its
first contact, then constructing the needed safe endpoint costs 49,506
and 51,397. All construction is paid, including work after contact. Keep
the existing macro-based stopping policy; do not assume that a faster
whole power automatically gives a faster first-contact query.

At horizon 10^50+13, the six-cell source (1,3,0,2,0,0) exercises a native
guard and coupled endpoint loop skipping. Both nested-guard settings give
the exact full profile and reach envelope; their costs are 4,019 and 4,031
selected operations, with 86 gates each. This verifies the large-horizon
control flow, not a uniform cheap-horizon theorem. The tests also cover
persistent kernels, all small initially unoccupied stopping cuts through
width seven, and failures across 157 small operation/record limits around
ledger and forest construction.

Retain the observer theorem and implementation as exact research tools.
Keep the original coupled engine as the performance baseline. The guard
policy now has a fair comparison and does not justify further threshold
or cut-search tuning. A counting advance requires a structural formula
or transformation for the smaller first-contact computations themselves,
with construction cost included.

A separate mathematical detour remains worthwhile: the nonprime erodible
contact-lattice problem has an exact residual integer quotient after its
known triangular minor is eliminated. Explaining that residual through
interacting prefixes would be substantive progress; enlarging its finite
census would not be. Neither this suggested direction nor the observer
closure establishes the original subexponential counting goal.
