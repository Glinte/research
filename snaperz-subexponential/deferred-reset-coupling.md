# Defer independent tree powers across coupled returns

The forest transformation admits exact batching across successive boundary
exchanges: retain each tree's state and timestamp, and evaluate its elapsed
ordinary power only when the controller next touches that tree. Terminal
observations can be deferred too, with no missing or repeated time interval.

On nineteen cold residual powers, this reduces selected operations from
802,724 to 658,271 (18.00%) relative to the eager coupled evaluator. Gates
fall from 101,194 to 97,746 (3.41%). All prefix kernels and actual exchanges
are identical. Three quiet controls have slightly more overhead, and six
interacting controls use more gates. Fewer power queries need not make
each child computation cheaper.

This is a useful composition of **child computations**, not a composition
that skips controller returns. The bound H<=K R from
[reset coupling](reset-coupling.md) still applies. No subexponential
canonical counter or new canonical period follows.

The subsequent [full-profile integration](coupled-profile-counter.md)
uses the native floor to supply marker histories on whole shields and
shares all budgets with the outer counter. It demonstrates complete
width-50 work savings and documents capped width-69 attempts. The separate
constructor/tail budgets and isolated-power totals below describe this
earlier standalone audit.

## 1. An exact representation at unequal timestamps

Recall the unique deficient-suffix factorization

    z = y_0 || 0 || y_1 || ... || 0 || y_d,

where each y_i is Catalan or empty. Ordinary sweeps preserve the separators
and independently advance the components. Unit input grafts the first
two trees; a pull clears the first root and detaches its children. Both
edits precede one ordinary sweep of the resulting suffix.

At global time t, store a component as (y,s), meaning its current word is

    A^(t-s) y.                                           (1)

Different trees may have different timestamps s. The following rules
preserve the exact whole suffix:

* A quiet interval of h sweeps only changes t to t+h.
* Before a unit input, evaluate (1) for the first two trees, graft them,
  and date the new tree at t. Leave every later tree unchanged. Set t<-t+1.
* Before a pull, evaluate (1) for the first tree. Read its actual head c.
  If c>0, clear that head, factor the resulting word, and date the detached
  components at t. If c=0, the first tree is empty and no edit is needed.
  Leave the remaining trees unchanged. Set t<-t+1.
* At the requested endpoint, evaluate (1) for all remaining components
  and reconstruct the suffix with its separators.

**Proof.** Quiet intervals follow directly from component independence.
At an edit, materializing its operands recovers exactly the words required
by the proved graft/detach identities. Dating the replacement at t makes
the next clock increment apply one ordinary sweep to it, as required.
Untouched components acquire the same extra sweep through their unchanged
timestamps. Induction proves the representation at every event and at
the final endpoint. Each queried component has width at most the right
block's width, strictly below the original full source width.

No silence hypothesis for the whole interacting prefix is needed. The
controller still constructs every zero/unit schedule from its actual
prefix state and obtains every pull payload from the computed forest.
No input word, period, or intermediate endpoint is supplied for free.

This is the usual deferred-evaluation principle applied to the exact
forest identities, not a claim of a new general evaluation technique.
The structural point is that changing the first trees does not invalidate
the phase or independent evolution of later components.

## 2. Preserve terminal counts when the last tree changes

Only the last component determines the physical suffix's terminal bit.
For a nonempty tree y dated at s, an ordinary power query of length t-s
also returns

    sum_(j=1..t-s) (A^j y)_last.                         (2)

Add (2) to the observation ledger **only when that component is currently
last**. An empty last component contributes zero. Its elapsed interval
still counts toward the observation clock.

An edit changes the last tree only in two cases: a graft when exactly two
trees remain, or a pull when exactly one tree remains. Both materialize
the old last tree before replacing it. Thus they flush its observation
interval through time t and start the new last component at t. The edit's
following sweep belongs to the new interval, starting at t+1.

No untouched component becomes last through some unrecorded change: edits
are confined to the beginning of the ordered forest. A last component is
either retained or itself consumed in the edit. Its successive intervals
therefore partition post-sweep times 1,...,H exactly. Flushing the final
last component completes the count. Over a full cycle its parity agrees
with the pre-sweep terminal-section parity needed for the pulse formula.

This observation rule is why simply summing every materialized tree's
terminal count would be wrong. Most components are internal, and their
own terminal bits are not the full system's terminal observation.

## 3. A query bound independent of empty pulls and untouched trees

Consider one power query, with only one final endpoint materialization.
Let m be the suffix width, M its initial mass, N its initial number of
nonempty components, U the number of unit arrivals, P the number of pulls,
C the sum of their payloads, and F the final number of all components.
Write Q for the number of nonempty, positive-duration ordinary child
power queries. All of these quantities refer to the constructed physical
history, not an externally supplied schedule.

**Theorem.** The evaluator satisfies

    Q <= min(3U+M, N+U+C) <= 2U+M+N,                    (3)
    number of materialization checks = 2U+P+F.           (4)

To prove the second bound in the minimum, treat each new component as a
separate instance. A nonempty instance is queried at most once: a graft
consumes it, a positive pull consumes it, or final output ends its life.
A zero pull has an empty first component and needs no power query. There
are N initial nonempty instances, U graft results, and at most c nonempty
children created by a pull of payload c. Thus Q<=N+U+C.

Alternatively, grafts make at most two queries each, positive pulls at
most one each, and final output at most N_f, the final number of nonempty
components. The number of positive pulls is at most C, and N_f<=M_f,
the final suffix mass. Since mass balance gives

    M_f = M+U-C >= 0,

we obtain Q<=2U+C+M_f=3U+M. Also C<=M+U yields the last inequality in (3).
Equation (4) counts the first two components at each arrival, the first
at every pull, and all final components. Empty checks and timestamp-only
advances remain paid operations.

The live forest always obeys

    sum(component widths) + number of components - 1 = m.

It therefore has at most m+1 records and at most m stored coordinates,
besides temporary surgery/output storage. The implementation uses a deque
so editing the first trees does not copy the untouched suffix references.
There are initially d+1 records; grafts create one each, and a positive
pull of payload c creates c+1. The audit checks this creation count and
the mass balance as well as (3)--(4).

The bound controls child **query count**, not their construction cost or
bit complexity. Grafting, splitting, prefix compilation and all child
answers are charged. Timestamp arithmetic involves integers up to H.
The implementation retains the existing separate caps for the constructor
and tail engine, and adds their selected work in the reported totals.
Live forest records also count against the constructor's record cap and
are released when a capped computation exits.

## 4. Cold controls and the remaining iteration cost

The [audit](deferred_reset_audit.py) starts fresh eager and deferred
engines on each saved source, using a cut at floor(width/2). Neither
receives the other's table or result. Independent scalar replay checks
every endpoint and terminal count. All controller ledger entries agree,
including unit arrivals, positive/zero pulls, prefix sweeps and return
blocks.

For the two designated width-34, horizon-435 sources:

| Source | Eager selected work | Deferred selected work | Eager gates | Deferred gates | Longest deferred duration |
| --- | ---: | ---: | ---: | ---: | ---: |
| A | 46,332 | 29,130 | 5,812 | 4,623 | 413 |
| B | 49,465 | 34,565 | 6,359 | 5,338 | 393 |

The new evaluators issue 73 and 80 child power queries. They still process
82 and 83 return blocks, with 81 and 82 pulls. The saved long component
powers replace many separate advances, but do not eliminate the prefix
controller's own iterations.

Across all nineteen sources, selected work falls 18.00% and gates 3.41%.
The three quiet controls increase selected work by 15, 13 and 13 operations;
their gates are unchanged. Six other controls have more gates, despite
lower selected work. The deferred child-query schedule changes recursive
construction and cache reuse, so the theorem does not promise monotone
savings for every input or cost measure.

Four longer cold controls also agree:

| Source | Horizon | Eager selected work | Deferred selected work | Eager gates | Deferred gates |
| --- | ---: | ---: | ---: | ---: | ---: |
| A | 870 | 107,767 | 81,891 | 14,170 | 12,711 |
| A | 1,740 | 250,888 | 207,176 | 33,088 | 31,955 |
| B | 870 | 124,747 | 97,389 | 16,156 | 14,539 |
| B | 1,740 | 233,276 | 183,198 | 30,107 | 28,010 |

No control here replaces the complete canonical counter or computes a
new width-69 result. All nonquiet controls still satisfy H<=K R. Batching
untouched child powers does not remove the literal controller barrier.

## 5. The attempted 208-sweep controller loop does not close

At time 53 of source A, the first seventeen coordinates are

    q=(2,3,1,0,4,0,0,0,2,1,1,0,2,1,1,1,3).

The next seven coordinates are 00 || (3,1,0,0) || 0. A bounded independent
gate calculation proves that the isolated 24-cell prefix returns after
208 sweeps as

    q || 00 || (3,1,0,0) || 0
       -> q || 00 || (1,3,0,0) || 0,

and its terminal cell stays zero throughout. Hence an arbitrary appended
suffix evolves independently for this particular interval.

However, starting from the resulting four-cell word (1,3,0,0), the isolated
prefix has a positive terminal at sweep 205 of the next proposed lap.
There is no reusable silent loop. Exhausting all fourteen Catalan
four-cell words finds just the displayed input with a silent return to
this q-section within 208 sweeps. This rejects the specific finite guard
closure, not larger controllers or more general transformations.

The [saved artifact](results/deferred-reset-coupling.json) records every
input, endpoint, first leakage time and q-section return. Constructing q
from the actual source and checking the fourteen inputs costs 2,965
scalar sweeps and 68,725 gates, separately from solver/reference work.
The failed repetition motivated the general deferred-tree representation;
the finite return table is never used by its constructor.

## 6. Verification and continuation

```sh
python -m unittest test_deferred_reset_coupling test_reset_coupling \
  test_periodic_prefix_profiles test_color_floor_profiles \
  test_autonomous_cut_obstruction
python deferred_reset_audit.py
```

Twenty-three related tests pass. The audit checks 8,220 queries on all Catalan states through width eight,
all nineteen saved powers, four longer controls, the observation clock,
query bounds, exact record creation and prefix table integrity. Independent
reference work totals 94,605 sweeps and 937,970 gates. Twenty-seven source
hashes and the preceding fixture's hash accompany the results. Tests also
cover four cut choices, scripted graft/pull sequences with changing last
trees, a clock above 10^30, and recovery after constructor or tail caps.

Retain this evaluator as the cheaper forest implementation on the measured
inputs. The next substantive counting step still needs an exact rule that
skips several **controller** returns with their feedback, endpoint, elapsed
time and terminal parity. Merely increasing prefix caches or postponing
more independent work cannot supply that missing rule. A mathematical
detour remains appropriate if no such family emerges; the main objective
is active and unachieved.
