# Ordinary sweeps as a repair of the physical functional graph

The physical sweep factors as an idempotent map after the ordinary sweep.
The changed arrows have an explicit Catalan parametrization. This gives
an exact weighted first-return map for A_N on C_(N-2), for every N>=3,
including its canonical root. One return can be constructed from a
supplied cycle of A_(N-1), retaining its endpoint, clock and exact
terminal-one count.

The reference constructor still traverses that smaller cycle. The
induced map is not identified with the original sweep at smaller width,
and there is no subexponential bound for constructing or iterating it.
This is a canonical-compatible reduction, not a proved acceleration.

## 1. An idempotent factorization

Use P_n for the physical sweep on C_(n+1), as in the
[payload record-maxima theorem](payload-record-maxima.md), and A_(n+1)
for the ordinary sweep on the same state space. Define D_n as follows.
If a state ends in the nonzero pattern

    (...,k,1,0^h),       k>=2, h>=1,

replace that tail by

    (...,k-1,1,1,0^(h-1));                                (1)

otherwise leave the state fixed. The displayed trailing zero exists:
an occupancy at least two immediately before a terminal one would
violate the Catalan suffix bound if that one were in the final cell.

Then, at every width,

    P_n = D_n A_(n+1),           D_n^2 = D_n.              (2)

To prove the factorization, run both sweeps until an actual discrepancy
can occur. Every nonterminal gate agrees. A rightmost occupancy of one
or two also agrees. At a rightmost occupancy k+1>=3, the ordinary rule
leaves (k,1,0,...), and its newly created singleton cannot advance.
The physical rule first pushes two units, then the new terminal pair
pushes one, leaving (k-1,1,1,...). There are no further discrepancies.

Conversely an ordinary output ending in (k>=2,1,0,...) must have arisen
from that last case. The gate producing k cannot have been a pull:
that would leave the next cell zero, which cannot later become one.
The final singleton also cannot have pushed right or pulled a nonzero
neighbor, as either would leave a different terminal pattern. Thus
these are exactly the changed outputs. Formula (1) ends in consecutive
ones and is fixed on its next application, proving idempotence.

For z in C_(n-1), let r be its rightmost occupied index and define

    B(z) = (z,0,0)+e_r+e_(r+1),
    G(z) = (z,0,0)+e_(r+1)+e_(r+2).                       (3)

These states are Catalan. B parametrizes all changed inputs of D_n
bijectively, G is injective, and their images are disjoint. Indeed,
given the bad terminal pattern, remove its final singleton and one
unit from the preceding segment, then delete two final zero cells.
This recovers z. The good pattern ends in two singleton cells, which
likewise recover z when removed. Consequently

    D_n(B(z))=G(z),       D_n(G(z))=G(z).

Let e(z)=A_(n+1)^(-1)B(z). The complete difference between the ordinary
and physical graphs is

    A_(n+1): e(z) -> B(z),
    P_n:     e(z) -> G(z),                                (4)

one arrow for each z in C_(n-1). All other arrows agree. In particular
B(z) are precisely the physical indegree-zero states, and G(z) the
indegree-two states. This independently explains the Catalan branch
count in the record-maxima theorem. Inverting one ordinary sweep takes
one right-to-left pass of inverse local gates; no long power is needed.

This connects the two dynamics through an idempotent retraction and
an explicit repair of a functional graph's branches and leaves. It
does not imply that the repair preserves its connected components.

## 2. A constant-size summary that detects the first changed arrow

For a physical lift over x, let r=r(x) and let j be its payload position.
The next ordinary and physical sweeps differ exactly when

    j=r and r(A_n x)=r+1.                                 (5)

At a rise the processed last piston segment has at least two pistons;
its joined payload makes the terminal physical occupancy at least
three. If the payload is farther right, or the last piston stays or
falls, the preceding gate analysis gives agreement.

For a supplied height history, restrict its payload map to initial
positions that never satisfy (5). Call this its safe partial map.
Each safe one-step map is injective: the rising step removes its
colliding input j=r; falls and stays were already injective. Thus a
safe history is a composition of partial injections.

Let M be the history's maximum height. The unrestricted payload normal
form sends all inputs at or below M+1 to only two outputs, and fixes
larger inputs. The safe map therefore has at most two surviving pairs

    initial position -> final position

at or below M+1, is undefined on all other such inputs, and is the
identity above M+1. Its summary has constant size. With relative
starting height zero the primitive surviving pairs are

| Increment | Surviving low pairs |
| --- | --- |
| -1 | 0 -> -1, 1 -> 1 |
| 0 | 0 -> 1, 1 -> 0 |
| +1 | 1 -> 2, 2 -> 1; input 0 is forbidden |

Composition retains the unrestricted walk summary and composes these
partial maps. It suffices to test at most four candidate inputs: the
first map's low keys and the translated second map's low keys. An
input above the first map's threshold is unchanged; if it lies below
the combined threshold, survival therefore requires a low key of the
second map. All other inputs are already covered or forbidden. At
most two candidates survive by injectivity and the unrestricted normal
form. This proves constant arithmetic work for composition.

For a concatenation program with g nodes, compile these summaries in
O(g) operations. To find the first forbidden step, skip a whole node
when its safe map is defined at the supplied payload. Otherwise test
its left child, then descend into the first unsafe child. A program of
depth d needs O(d) such queries. A balanced explicit history of length
p has O(p) construction work and O(log p) query work. Repeated programs
can be built by binary powering with O(log q) additional nodes.

The skipped nodes' unrestricted summaries compose to give the exact
safe-prefix length, payload endpoint and physical terminal count. The
last observable uses the additional ceiling-visit integer proved in
section 7 of the record-maxima note. All clocks and counts retain their
integer bit costs. An abstract height history is not, by itself, a
certificate that a Catalan state realizes it.

## 3. An exact section at every width, preserving the canonical root

Set N=n+1>=3. The changed sources

    E_N={e(z): z in C_(N-2)}

form a section for the ordinary cycles that meet this set. Their first
positive return induces a permutation H_N of C_(N-2). Assign each edge
its elapsed ordinary sweeps and its pre-step terminal-one count. The
canonical root is retained exactly:

    e(R_(N-2)) = R_N,                                    (6)

because A_N R_N=(N-1,1,0,...)=B(R_(N-2)). Thus summing the clocks and
terminal counts around the H_N orbit of R_(N-2) gives p_N and v_N.
The pulse count then follows from the established section-parity theorem.

Here is a constructive formula for one weighted edge. Begin at e(z)
and take its ordinary step to B(z). Deleting the payload from B(z)
gives the smaller base state

    U(z)=(z,0)+e_r in C_(N-1),

with payload at r+1. Supply its primitive A_(N-1) cycle, of period p,
including its states and rightmost-position history. Follow the physical
lift from B(z) until its first forbidden step (5). Before that step,
ordinary and physical dynamics agree. Its source is the next section
point e(w), and the return has clock 1+t, where t is the safe-prefix
length. The endpoint is the base state at t modulo p plus the payload
given by the prefix summary. Apply one ordinary sweep and decode its
bad output using (3) to recover w.

The terminal count is the safe prefix's physical terminal count plus
the initial state's final coordinate. That initial coordinate is zero
for every changed source, but the implementation includes it directly.
No intermediate source belongs to E_N, by the definition of the first
forbidden step. This is an exact first return, not an arbitrarily chosen
checkpoint interval.

Three copies of the supplied base cycle suffice to find the forbidden
step. Every physical lift reaches the recurrent part in fewer than p
steps, and its physical period there divides 2p by the payload cycle
classification. If no discrepancy occurred during the first 3p steps,
the path from B(z) would repeat a state while following ordinary
permutation arrows. This is impossible: a repeated forward path of a
permutation starts on a cycle, whereas B(z) has no physical predecessor.
Therefore t<3p. The bound uses a known base cycle; it does not bound the
cost of finding that cycle from its initial state.

The reference `construct_return` explicitly finds that one base cycle,
builds a balanced history and queries three repeated copies. Its cost
is O(Np) ordinary gate/coordinate work plus O(p) summary operations and
the associated integer arithmetic. Its storage includes all p smaller
states. An optional explicit base-sweep limit stops a finite experiment
without pretending that unconstructed work is free.

## 4. What a recursive continuation must establish

The section map H_N acts on a smaller Catalan set, but differs from
A_(N-2) already at N=4: H_4 fixes both C_2 states, with clocks three
and six, whereas A_2 exchanges them. Its weighted edge constructor
presently calls full cycles at width N-1. Calling a period counter for that width would
not by itself supply the ordered state and height history used above.
The needed next result is a family of such history/return queries that
closes under reduction, or a direct compressed construction of those
histories and the next exceptional event.

The surgery can cross smaller base cycles. For example, at base width
four the projections of B(1,1,1) and G(1,1,1) are respectively
(1,1,2,0) and (1,1,1,1), which belong to different A_4 cycles. Thus a
proof cannot restrict every subsequent query to the smaller canonical
orbit. The root is preserved by (6); all later smaller queries still
require accounting.

No general speedup follows merely from the section's size C_(N-2),
the constant-size safe map, or the O(log p) event query after O(p)
history construction. The finite controls below charge that construction
and compare it with direct source simulation.

### Shared histories recover exactly the earlier full-cycle catalogue

`CycleCache` stores each discovered smaller cycle once, with a balanced
height program. A query at another phase uses two program intervals
and concatenates them. This costs O(log p) summary operations per
rotation, without rebuilding or replaying the p-step history. All
initial cycle discovery and stored states remain charged.

There is an exact reason this does not avoid the
[earlier catalogue obstruction](even-peak-contraction.md#4-why-a-complete-lower-cycle-atlas-is-not-the-next-constructor).
For any ordinary cycle C meeting E_N, let U be the union of all smaller
A_(N-1) cycles that contain projections of states in C. The cached
return construction builds exactly U.

Every requested initial state U(z) projects the actual source-cycle
state B(z), so every built smaller cycle lies in U. Conversely, the
safe intervals partition C after its exceptional arrows. Within each
interval, including its final exceptional source, projection follows
the smaller ordinary cycle being queried. Thus every projected state
lies in the cache. Closing those smaller cycles proves equality.

For the even canonical cycle, the known projection bijection gives
|pi(C)|=p_N-1. The cache therefore constructs at least p_N-1 states.
At every width the elementary fibre bound |pi^(-1)(x)|<=N gives the
weaker bound |U|>=ceil(p_N/N). These are period-relative work bounds;
neither assumes exponential canonical periods nor excludes compressed
histories. They exclude explicit complete-cycle discovery as the source
of a superpolynomial improvement over direct orbit traversal.

The earlier ECO probe already recorded the exceptional-source condition
(5) and this full-cycle reuse problem. The additions here are the
idempotent factorization, the explicit smaller labels and weighted
section, and the closed safe-map summaries with first-event queries.
This experiment is closed as a complete-cycle caching route. A future
algorithm must construct the needed compressed histories or partial
return information without materializing their complete smaller cycles.

## 5. Independent verification and actual construction costs

Six surgery tests, together with five payload-summary tests, check the
implementation. Safe-map composition and exact first exceptions are
exhausted on all 3,280 height walks of length at most seven, including
all relevant initial payloads. The tests also exercise interval reuse,
explicit simulation limits, count conventions and the nonidentity with
the smaller ordinary sweep.

The separate audit builds the ordinary and physical graphs on all
23,710 Catalan states at widths three through ten. It verifies (2),
idempotence, (3)--(5), the branch/leaf labels and every one of the 2,055
weighted returns. Complete ordinary cycles independently supply the
next marked state, its first-return clock and terminal count. Their
return tables are permutations. Reference return construction uses
98,618 smaller sweeps and 763,285 smaller gates; full-graph verification
uses 203,524 ordinary gates and the same number of physical gate slots,
with its terminal scans separately recorded.

Additional canonical checks through width 24 verify every weighted edge
and the cache-union identity. Selected results are:

| N | p_N | Section returns | Distinct smaller cycles built | Smaller states built |
| --- | ---: | ---: | ---: | ---: |
| 16 | 466 | 69 | 22 | 5,972 |
| 17 | 467 | 1 | 1 | 466 |
| 19 | 936 | 175 | 2 | 935 |
| 20 | 470 | 73 | 3 | 2,339 |
| 22 | 940 | 68 | 8 | 14,045 |
| 24 | 942 | 93 | 17 | 79,609 |

At width 24 the largest section gap is only 26, yet discovering the
queried smaller cycles costs 1,751,398 local gates, versus 21,666 for
direct canonical traversal, before summary construction is added.
This repeats the earlier catalogue's exact 79,609-state total because
the two constructions build the same union, not by coincidence.
Each canonical verification is capped at one million source sweeps;
each cached construction is capped at 500,000 smaller sweeps. All the
reported runs complete within those caps. Rebuilding comparisons are
limited to widths through twenty.

Two large supplied-program controls isolate the summary's capability.
An actual three-cycle at width four with an isolated terminal payload
is repeated 10^100+1 times using 439 history joins; its full safe
interval, endpoint and terminal count are correct. An explicitly
abstract rise/fall history locates its first exception after
2(10^100+1) steps using 877 joins and 217 guard queries. The latter is
a legal height walk, not an asserted blockless orbit. Neither control
constructs an unknown canonical history. Detailed work counts and six
source hashes are saved in `results/payload-sweep-surgery.json`.
