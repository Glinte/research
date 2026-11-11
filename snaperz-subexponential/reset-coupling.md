# Coupled reset returns through a Catalan forest

There is now a constructed return transformation for the saved interacting
cores. It computes the left block's schedule up to its next pull, evaluates
the right block through smaller ordinary Catalan powers, then reads the
actual right head and updates both blocks. The boundary history is produced
by the constructor; it is not supplied as an oracle.

The right block has an exact ordered-forest representation. Unit arrivals
graft the next tree onto the first root; a pull detaches that root's
children. Between exchanges, the forest trees evolve independently.
The left open map is injective, so its compiled graph consists of chains
and quiet cycles. Every prefix state is swept and stored once.

On nineteen cold residual powers, total selected work falls 28.34% and
gates 58.67% relative to the preceding recursive engine. Two controls
are worse in selected work. This is a power transformation, not an
integrated complete canonical counter. Its remaining problem is explicit
iteration of the coupled returns: without a quiet-cycle answer, a
traversal of H sweeps requires H<=K R, where K is the number of compiled
prefix states and R the number of processed return blocks.

The [deferred follow-up](deferred-reset-coupling.md) keeps this controller
and batches untouched child trees across several returns, with exact
terminal observations. It reduces the measured forest work further,
while retaining the same K, R and iteration barrier.

The later [complete-counter integration](coupled-profile-counter.md)
supplies exact marker histories on native whole shields and brings all
recursive work under shared caps. Its full-counter results are separate
from the isolated power measurements and persistent compiler accounting
in this original construction.

## 1. Every deficient suffix is an invariant forest

Let

    D_m = {z>=0 : sum(z[i:]) <= m-i for every 0<=i<m}.

This is the suffix-capacity domain used in the earlier wave and driven
block work. Every suffix of a Catalan state belongs to it. Set
d=m-sum(z), and let h_k=sum_(i<k)(z_i-1), with h_0=0. The condition
z in D_m is equivalent to h_k>=-d for every k and h_m=-d.

At the first crossing of each height -1,...,-d the step must be a zero
coordinate. Remove these d separators. The resulting words give the
unique decomposition

    z = y_0 || 0 || y_1 || 0 || ... || 0 || y_d,          (1)

where every y_i is Catalan or empty. Before each first crossing the
height stays above the current record minimum and returns to it, so
each segment has the required nonnegative prefix heights and mass equal
to its width. The last segment has the same property by h_k>=-d.

Every Catalan word has terminal coordinate at most one, at every phase.
Its gate against a zero separator is therefore inactive, as is the
zero's gate against the next segment. Consequently

    A_m^t z = A^t y_0 || 0 || ... || 0 || A^t y_d.        (2)

The separator positions and component widths stay fixed under ordinary
powers. The full terminal count comes from the last component; it is
zero when that component is empty. The component widths sum to m-d,
the mass of z, and each is at most m.

### The tree interpretation and exact surgery

For a Catalan word y of width r, append one zero. The word y||0 is the
preorder outdegree sequence of a plane rooted tree with r+1 vertices:
the number of open child slots is one plus the running surplus, positive
before the final zero and zero afterward. This also constructs the tree
uniquely. Thus z||0 describes an ordered forest of d+1 rooted trees.

If d>=1, adding one unit to z's head merges its first two components.
In tree terms it attaches the second tree as the last child of the first
root. On words, concatenate y_0||0||y_1 and increment its first coordinate;
the result is Catalan. This includes an empty y_0, which represents an
isolated root. All later components retain their order.

If the head has occupancy b, clearing it detaches all b children of the
first root. The new forest starts with that isolated root followed by
its b ordered subtrees, then the previously remaining trees. Equivalently,
factor (0,y_0[1:]) by (1), obtaining b+1 components. If the first component
is empty, b=0 and clearing the physical zero changes nothing.

For example, the first two tree words (2,0) and (1) graft to (3,0,0,1).
Clearing that merged head produces components (),(),(),(1): the isolated
root, its first two leaf children, and its final unary subtree. An actual
arrival or pull is followed by one ordinary sweep on the resulting forest.

These are exact physical operations. They do not identify the ordinary
Snaperz action on each tree with a simpler standard tree action.

## 2. A left kernel constructs the next interaction

Split a Catalan source x=q||z after b cells, with 1<=b<n. The prefix q
has nonnegative prefix heights and mass b+s, where s>=0. Its suffix z
belongs to D_(n-b) and has deficit s.

Before consulting z, perform the internal sweep a=A_b q. Its terminal
coordinate determines the boundary action:

* If a_last=0, emit zero and retain q'=a.
* If a_last>=2, emit one and retain q'=a-e_last.
* If a_last=1, stop at a pending pull. The actual suffix head is needed.

The first two cases define a partial open map T on q, with output in
{0,1}. They depend only on the prefix. A pending pull includes the case
where the actual suffix head will turn out to be zero; that demand must
not be discarded.

Internal gates preserve every prefix height. A unit can be emitted only
when the internally swept terminal is at least two. Its final height is
then at least one, so subtracting the unit preserves the last prefix
inequality too. Each unit emission reduces s by one. Therefore:

    number of unit arrivals before the next pull <= initial surplus s. (3)

This bound is independent of the elapsed clock. The intervening zero
runs can be long. Store the times of the at most s unit emissions and
the elapsed time to the pending pull. Zero runs use (2), and every unit
arrival uses the graft operation followed by one forest sweep.

If the computed suffix at the pull is z'=(c,w), complete that physical
sweep by

    q_new = a + c e_last,
    z_new = A_(n-b)(0,w).                                (4)

The prefix terminal was one, so (4) is exactly the gate (1,c)->(1+c,0)
and the remaining suffix gates. The payload c is read from the evaluated
forest, not predicted or fitted. The new whole state is the ordinary
successor, so it remains Catalan and the same construction applies again.

Thus the induced family closes on a prefix controller plus a deficient
forest. One finite return uses at most 2s+2 forest powers, counting unit
steps, zero gaps and the final pull step. Each individual Catalan child
query has width at most n-b, strictly smaller than the original width.
All child construction work is paid. The number of returns is a separate
quantity; strict reduction of child widths does not bound it.

## 3. The open map is injective, with no hidden transient into a cycle

The ordinary sweep is bijective on nonnegative words of each fixed mass.
The inverse of T is determined by its output state's last coordinate:

    T^-1(y) = A_b^-1(y)             if y_last=0,
              A_b^-1(y+e_last)     if y_last>=1.          (5)

Indeed the zero-output case ends with terminal zero, and the unit-output
case ends with positive terminal. These disjoint cases uniquely recover
the predecessor and its emitted bit. The potential inverse of a positive
terminal may exceed a chosen mass budget, but injectivity on a bounded
domain is unaffected.

Since mass never increases under T, a closed T cycle emits no units.
Every phase then has terminal zero and follows its ordinary sweep.
Injectivity forbids any transient path entering this cycle. On a finite
mass-bounded domain, every component is therefore a chain ending at a
pending pull, or a closed ordinary silent cycle.

The implementation stores each pull chain backwards from its last
pre-pull state. That state's index is zero; a state at index j has exactly
j+1 sweeps left to the pull. If a new path reaches an already stored
chain, it must meet its outermost stored predecessor. Reaching an interior
state would contradict the unique predecessor in (5). New states can
therefore be appended to the backwards list without copying earlier
states or changing their indices. A quiet cycle is stored once in
forward order and answered by modular arithmetic.

Every new state gets one internal sweep and one memo entry. On a completed
construction,

    kernel sweeps = memo entries = total stored chain/cycle states = K. (6)

This includes kernels whose next pull lies beyond the requested finite
horizon: their construction is paid even if only an initial part is used.
The explicit sweep, operation and record caps remain applicable.

For outer mass at most N and prefix widths at most B, a coarse uniform
bound is

    K <= S(N,B) = sum_(b=1..B) binom(N+b,b)
                = binom(N+B+1,B)-1.                     (7)

The prefix inequalities only reduce this count. Kernel construction takes
O(B K) coordinate work and storage, up to ordinary integer and dictionary
costs; chain extensions introduce no quadratic duplication. Subsequent
kernel requests, forest surgery and child queries are additional work.

At fixed B the bound is polynomial in N; for B=o(N), S(N,B)=exp(o(N)).
The audit's balanced split b=floor(n/2) is a practical test policy, not
that sublinear-width regime. Neither choice by itself yields a
subexponential bound for the full coupled computation.

## 4. Exact powers and observations

For a requested duration H, evaluate complete pull returns while they
fit. In the last finite return, truncate the stored unit schedule and
read the exact prefix endpoint from its chain. On a quiet cycle, advance
the prefix by its phase and evaluate one remaining forest power. This
retains the requested endpoint and elapsed clock without replaying the
full source.

Terminal observations use the existing profile convention: sum the full
terminal-one bit at post-sweep times 1,...,H. Forest powers supply the
last component's count, and graft/pull steps supply their resulting
forest count. This handles a one-cell right block too. Over a complete
cycle the post-sweep sum equals the pre-sweep section count, so its parity
is the required terminal-section parity. No midpoint reconstruction is
needed for that full-cycle readout.

The new public evaluator returns endpoint, clock and terminal count.
It does not yet return the deletion histories of every initial prefix
marker. Consequently it is not silently substituted for the full profile
interface in the canonical counter. The native shielded powers have
simple marker readouts, but a complete-counter integration and its cost
would still need a separate audit.

## 5. Cold measurements on actual interacting cores

All nineteen sources and horizons come from the preceding
[autonomous-cut audit](autonomous-cut-obstruction.md). For each source,
start a fresh existing periodic-prefix engine and a fresh coupled engine.
Use b=floor(n/2); no period, endpoint or boundary schedule is supplied.
Add the coupled constructor's complete ledger to its Catalan tail engine's
ledger. Every result agrees with independent scalar replay.

The two designated width-34, horizon-435 controls give:

| Control | Previous selected ops | Coupled selected ops | Previous gates | Coupled gates | K | Return blocks |
|---|---:|---:|---:|---:|---:|---:|
| 31-cell interacting core | 66,393 | 46,332 | 14,959 | 5,812 | 251 | 82 |
| 32-cell interacting core | 66,393 | 49,465 | 14,959 | 6,359 | 274 | 83 |

Their selected-work savings are 30.22% and 25.50%; gate savings are
61.15% and 57.49%. The largest Catalan tail queries have width fifteen.
The runs process 81 and 82 actual pulls, including 35 and 36 zero-payload
pulls. Their quiet clocks plus pull counts equal 435 exactly.

Across all nineteen cold powers, selected operations fall from 1,120,158
to 802,724 (28.34%), and gates from 244,864 to 101,194 (58.67%). Three
controls use a compiled quiet cycle, while the other sixteen process
actual interacting returns. Two controls use more selected work: 86,284
versus 66,079, and 60,658 versus 51,388. Thus this is not a uniform speedup.
These totals concern selected power queries, not complete erasure codes
or canonical period counts.

The constructor and tail engine have separate caps of two million sweeps,
300 million selected operations and 200,000 logical record references.
Their work is added, and the separate caps are explicit in the evidence.
The ledgers are neither complete bit-work measurements nor resident-memory
measurements. No change to the width-69 counter's status is claimed.

## 6. Why explicit reset iteration still cannot bypass a long period

Consider a traversal of H sweeps made entirely of finite reset kernels,
with a possible truncated last kernel. Let K count all explicitly compiled
prefix states, including paid precomputation, and let R count the return
blocks processed by the traversal. A finite kernel cannot repeat a state
before its pull, so each block advances at most K sweeps. Hence

    H <= K R,              K+R >= 2 sqrt(H).              (8)

Every compiled state and every processed block costs at least one
operation. Thus this explicit-state, explicit-return implementation has
an Omega(sqrt(H)) work barrier, even before charging its suffix queries.
Varying the proper cut between blocks does not remove the bound if K
counts states at all widths. A more compressed certificate or a direct
iteration of several coupled returns is outside this model.

There is no permanent quiet-prefix exception on a canonical cycle.
During the root's expansion to the all-one state, every proper cut sends
mass rightward. Such an event recurs each period. An indefinitely quiet
kernel at any phase would make its cut inactive forever, contradicting
that recurrence. Therefore any period counter traversing a complete
canonical lap by this method obeys (8) with H=p_n.

This is an unconditional bound in the period, not an exponential lower
bound in n. No exponential lower bound on p_n has been proved. The result
means that a subexponential guarantee must either bound p_n itself or
add a mechanism that skips multiple coupled returns without listing them.
The subexponential kernel-table bound alone does not supply that mechanism.

The longer finite controls agree with that practical concern. For the
two designated sources, increasing H from 435 to 870 and 1,740 grows
(K,R) from (251,82) to (676,188),(1498,387), and from (274,83) to
(712,191),(1378,375). These are measurements, not asymptotic estimates;
no inter-return compression is claimed.

## 7. Verification and next target

Eighteen tests pass with the compiler, floor and autonomous-cut suites.
The new tests exhaust the deficient forest operations through width seven
and all Catalan sources through width seven under four cut choices and
four horizons. They verify every stored kernel transition, unit-arrival
surplus bounds, cap cleanup, the two actual hard powers, and a quiet-cycle
power at time 10^30+7 with its exact terminal count.
They also independently check open-map injectivity across all masses
through eight at widths one through four.

The [fresh audit](reset_coupling_audit.py) independently verifies:

* all nineteen cold residual powers and four longer cold controls;
* 8,220 power queries over all 2,055 Catalan states through width eight;
* 4,110 forest-power factorizations on all 2,055 deficient words through
  width seven;
* one stored state per compiler sweep, the surplus bound at every stored
  phase, and H<=K R on every control without a quiet-cycle answer.

Independent references use 149,933 sweeps and 1,092,098 gates. Twenty-four
source hashes and one fixture hash identify the saved evidence. Earlier
exploratory cut comparisons and the flat suffix prototype are outside
these fresh totals.

The next constructive question is now precise: find a composable identity
for several successive forest grafts, root detachments and ordinary
child powers, with the actual prefix controller included. It must skip
multiple nonzero exchanges on a saved hard input and preserve endpoint,
clock and terminal parity with all guards constructed. Merely increasing
the prefix width, caching more literal chains, or merging zero-payload
pulls does not remove (8). Keep this exact forest reduction as a building
block; the subexponential canonical objective remains open.

Implementation: [reset_coupling.py](reset_coupling.py).
Evidence: [results/reset-coupling.json](results/reset-coupling.json).

```sh
python -m unittest test_reset_coupling test_periodic_prefix_profiles test_color_floor_profiles test_autonomous_cut_obstruction
python reset_coupling_audit.py
```
