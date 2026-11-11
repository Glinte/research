# Prefix flow balance admits spurious canonical returns

**Theorem.** Retain the first k cells of a width-n state, with k<n, and
allow every projected sweep edge having a valid Catalan witness. Even
if witnesses are required to be erodible, this graph has a root-return
walk of length

    L_k(n)=n+p_(k+1)-(k+1).                              (1)

It has exactly one root departure. Hence its integer edge counts form
a balanced circulation with root count one and total mass L_k(n).

The true canonical period satisfies p_n>=2n-2. Consequently, for every
fixed k, the prefix-flow relaxation strictly undercounts at every

    n >= max(k+2, p_(k+1)-k+2).                         (2)

There is also a near-complete-information obstruction: **retaining the
first n-2 cells still undercounts at infinitely many widths.** No
unproved growth assumption or complexity hypothesis is needed.

This rules out computing the exact period by minimizing stationary
prefix-flow mass, or maximizing root density under the same constraints.
It does not rule out direct canonical-set counting, nonlocal constraints,
or a different representation with proved aggregate rules. The graph's
shortest return remains a sound lower bound. Earlier
[prefix bounds](canonical-period-bounds.md) already proved that the
corresponding completion-count upper bound stays large; the new result
constructs explicit false returns, including with only two hidden cells.

The later [pair-marginal theorem](pair-marginal-obstruction.md) goes
beyond prefixes: stationarity of every coordinate pair, including
distant pairs, still admits incorrect occupation totals at infinitely
many widths. Its counterexamples use only true canonical states and
survive an exact canonical-domain restriction. It separately covers
integer weights in {0,1,2} and fractional weights bounded by one;
Boolean 0/1 constraints remain outside that extension.

## 1. The exact relaxation and its counting objective

Let pi_k(x) be the first k occupancies of x in C_n. Form a directed graph
with an edge P -> Q whenever some x in C_n satisfies

    pi_k(x)=P,       pi_k(A_n x)=Q.

The stronger promised version allows only x in the erodible set E_n.
Both are considered below. The root vertex r=(n,0,...,0) has only one
full-state completion, R_n, so there is no ambiguity in the root marker.

Introduce a nonnegative flow f_e on every edge, require conservation at
each vertex, and normalize the outgoing root flow to one. Minimize

    sum_e f_e.                                         (3)

The optimum is the length of a shortest positive root cycle. Decompose
a feasible circulation into directed simple cycles. Nonroot cycles
only increase (3) and may be removed; the coefficients of the remaining
root cycles sum to one. Their objective is a convex combination of
their lengths, minimized by a shortest one. Integer flows give the same
optimum. Thus using fractional stationary measures instead of integer
event counts does not repair this relaxation. With total flow normalized
to one instead, maximal root flow is the reciprocal of the same shortest
cycle length.

An actual canonical lap supplies a feasible flow of mass p_n. The
construction below supplies another feasible flow, often with much less
mass. Balance and a unit root count do not enforce consistent hidden
states across successive edges.
With full physical states as vertices, (3) would be exact because the
permutation graph consists of disjoint cycles. The attempted shortcut
is to compress that occupation-measure formulation without enumerating
the physical states; the following theorem identifies a failure of
prefix-based compression.

## 2. Two physical identities

First, the root expands to all ones in n-1 sweeps:

    A_n^t R_n=(n-t,1^t,0^(n-t-1)),       0<=t<=n-1.

From the all-one state, track the unit in the rightmost cell. A forward
sweep moves any particular unit left by at most one cell: a left move
at gate i occurs after every gate farther left has already run. Reaching
R_n therefore requires at least n-1 more sweeps. This proves

    p_n >= 2n-2,       n>=2.                            (4)

It is also implied by the independently proved
[terminal-section gap](inverse-silence-counting.md#3-an-exact-easy-scalar-rule-and-its-expensive-exceptions)
q(1^n)=2n-2. The implemented elementary period bound now uses (4).

Second, put I=A^(-1) and u_j=I_j^j R_j. For n>j>=1,

    I_n^j R_n = u_j || (n-j) || 0^(n-j-1).              (5)

Here u_j has length and mass j and is independent of n. For j=1, the
identity is the direct inverse gate R_n -> (1,n-1,0,...). For induction,
the rightmost nonzero pile n-j>=2 splits under the next inverse sweep
into 1 and n-j-1. The remaining inverse gates act on u_j||1, producing
I_(j+1)(u_j||1). At width j+1, (5) already says
I_(j+1)^j R_(j+1)=u_j||1, so this new prefix is u_(j+1).
This proves (5) at every width by induction.

## 3. Constructing the false return

Set m=k+1. By (4), p_m>=2k. Join these three projected paths:

1. Follow the actual width-n root for n-1 sweeps to 1^n.
2. In width m, start at 1^m and follow its canonical cycle for
   h=p_m-2k sweeps. For each lower state y used as an edge source, take
   the width-n witness y||R_(n-m), omitting the tail if n=m.
3. Follow the actual width-n path from I_n^k R_n to R_n, taking k sweeps.

All local edges in step 2 are valid. The first k outputs of a sweep
depend only on the first k+1 inputs, so the appended root does not change
those outputs. Each concatenation is Catalan. Moreover y is canonical
and hence erodible, and the proved
[root-append identity](eroding-prefix-invariant.md) gives
c(y||R_l)=c(y)=0. The sources and targets of every middle edge are
therefore erodible. The other two pieces are genuinely canonical at
width n, so all their witnesses are erodible too.

The first join has prefix 1^k. At the second join, step 2 ends at

    A_m^(k+h) R_m = A_m^(p_m-k) R_m = I_m^k R_m.

By (5), its first k coordinates are u_k, exactly those of I_n^k R_n.
The projected paths therefore join. Their total length is

    (n-1)+(p_m-2k)+k = n+p_m-m,

which proves (1). The root prefix occurs only at the beginning and end:
the first and last pieces have no intermediate root; in the middle,
the head is at most m<n, or, when m=n, the relevant canonical phases
are between k and p_m-k and exclude the root.

The full states at the joins need not agree. The middle sources also
reinitialize the appended tail at each step. That deliberate freedom is
exactly what the prefix-flow relaxation permits; no single physical
trajectory is being claimed. The certificate records and verifies these
full-state mismatches separately from the matching prefixes.

Comparing (1) with (4) proves (2). Some explicit thresholds are:

| Retained k | p_(k+1) | Constructed return | Failure guaranteed for all n at least |
|---:|---:|---:|---:|
| 1 | 2 | n | 3 |
| 2 | 5 | n+2 | 5 |
| 3 | 6 | n+2 | 5 |
| 4 | 13 | n+8 | 11 |
| 8 | 31 | n+22 | 25 |
| 12 | 129 | n+116 | 119 |
| 16 | 467 | n+450 | 453 |

These are sufficient thresholds, not claims that shorter graph cycles
do not exist or that failure starts exactly there. For example the
width-50, k=16 certificate has length 500, while a separately simulated
canonical lap has period 439822. At width 1000, the same construction
has length 1450<1998<=p_1000; the latter failure needs no width-1000 lap.
Since p_(k+1)<4^(k+1), any k=o(log n) also eventually satisfies (2).

## 4. Even two hidden cells fail infinitely often

Take k=n-2 in (1). The prefix graph has a return of length

    p_(n-1)+1.                                         (6)

It is strictly spurious whenever p_n>p_(n-1)+1. Such widths must occur
infinitely often. Otherwise, from some width onward all period increments
would be at most one, giving p_n<=n+C for a fixed C. This contradicts
(4) as n grows. Negative increments cause no problem for this argument.

Every coarser leading-prefix observation inherits the same projected
walk. Thus no scheme that always retains at most n-2 leading cells and
uses only their feasible stationary edge flows can have an exact
minimum-mass period formula at every sufficiently large width.

This conclusion is not asserted at every individual width. A full n-1
cell prefix determines the last cell by total mass and is lossless, so
it lies exactly outside this result. Additional nonlocal marginal or
history constraints can exclude the false flow, but their size and
construction cost must be accounted for.

## 5. The general graph-size obstruction behind the relaxation

There is a broader necessary condition for explicit shortest-return
models. Suppose a true canonical lap with q steps projects to a closed
walk in a graph with a designated root, and every projected edge retains
its strictly positive physical duration. Suppose the graph's minimum
root-return cost is required to equal the full physical period p.

If the projected walk has a repeated internal vertex, deleting the
intervening positive-cost closed subwalk gives a strictly cheaper root
return. An early root revisit already gives a cheaper return too.
Consequently the q vertices before the final return must all be distinct:

    number of explicit graph vertices >= q.             (7)

For ordinary sweeps, q=p. For return steps with durations at most W,
q>=p/W. In particular, the certified sixteen-cell return model has
W=n+450, so an exact explicit positive-clock shortest-return graph
requires at least p_n/(n+450) vertices. Adding finite history or schedule
memory to this graph does not remove (7).

This is a lower bound relative to p_n, not a claim that p_n grows
exponentially. It excludes obtaining an asymptotic separation from
orbit traversal through a small explicit graph with polynomial-duration
steps. It assumes that the canonical traversal is represented and that
minimum return cost is the readout. A direct arithmetic answer, an
implicit graph with efficient symbolic optimization, or independently
constructed exponentially long macrosteps remains outside the theorem.
Zero-cost corrections or potential-shifted clocks also require a
different argument; strict positivity is essential to the deletion proof.

## 6. Verification and consequence

[prefix_flow_shortcut.py](prefix_flow_shortcut.py) constructs the three
pieces, supplies a complete physical witness for every edge, and records
full-state seams. Its independent verifier replays each sweep, checks
Catalan validity, checks membership in the existing exact prefix graph,
and checks the canonical/root-append decomposition supporting erodibility.
It verifies exactly one root departure and a closed prefix path.

The [audit](prefix_flow_audit.py) checks prefixes 1 through 16 at their
proved failure thresholds and five cells above, plus width 1000 for
k=16: 33 certificates, each independently replayed. Their 7994 edge
witnesses are explicit; construction and replay each use 3502646 large
sweep gates, with inverse and smaller-width work charged separately.
There are 49 small comparisons against complete prefix graphs and fresh
physical periods. A separate fresh width-50 lap checks the 500 versus
439822 example; its cost is charged separately. The large-width failures
use only (4), not guessed periods. Results and source hashes are in
[the certificate record](results/prefix-flow-obstruction.json).

Forty-one focused tests pass across the new constructor and the existing
prefix-bound implementation, including exact full-state edges,
near-full-prefix controls, independent erasure simulations for every
small witness, strengthened lower bounds, and rejected
corrupt certificates. The updated period-bound helper remains a sound
bound algorithm. The older saved bound tables predate its stronger
elementary lower bound and are retained as historical measurements.

This rejects a concrete aggregate-counting route without demanding an
exact time series or a common deterministic A/F quotient. Exact
canonical-set counting remains open. A useful next candidate must impose
nonlocal compatibility without expanding into a phase-by-phase explicit
positive-clock graph.
