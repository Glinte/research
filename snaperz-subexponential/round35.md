# Round 35 — count marked intervals, and test their compilation

**Later improvement:** the [static canonical-count theorem](canonical-membership-counting.md)
replaces the stronger time-interval interface below by the canonical
orbit size and the parity of its terminal-one subset. The aggregate
implementation now uses that readout and no powered midpoint query.
The historical construction benchmarks below are unchanged.

Date: 2026-09-11. Objective: exact `exp(o(L))` pulse counting.

**Outcome:** a precise sufficient interface based on three integer counts,
two working symbolic counters, and negative scaling evidence for the tested
global BDD power compiler. **No subexponential algorithm has been found.**

This round uses the sweep, Catalan permutation theorem, and midpoint formula
from the supplied ledger. It does not independently audit all rounds 1–34.
The interval arguments below are elementary deductions from those premises,
not claims of a new general reachability technique.

## 1. Direct counting does not require a phase quotient

Write `A=A_L`, `R=R_L`, `p=p_L`, and `C=|C_L|`. For integer `N>=0`, define

\[
P_N=\{x\in\mathcal C_L:\exists j\in[0,N),\ A^j x=R\}.
\]

Because A is a permutation, these are precisely the first N points of the
backward orbit of R, with repetitions discarded. Therefore

\[
P_N=\{A^{-j}R:0\le j<N\},\qquad |P_N|=\min(N,p).
\]

In particular, since `p<=C`,

\[
\boxed{p=|P_C|.}
\]

Let `H_1={x:h(x)=1}` and `d(N)=|P_N intersect H_1|`. For even p put `t=p/2`.
Since `t<p`,

\[
P_{t+1}\setminus P_t=\{A^{-t}R\}=\{A^tR\}.
\]

Consequently the ledger's winner formula becomes

\[
\boxed{\varepsilon=d(p/2+1)-d(p/2)\quad\text{if }p\text{ is even}.}
\]

For odd p, epsilon is zero. Thus **one unrestricted interval cardinality and
at most two height-restricted cardinalities determine the entire physical
answer**. Every queried horizon is at most C and has O(L) bits because C<4^L.

**Conditional algorithmic statement [T]:** a uniform exact procedure for
these interval cardinalities, for arbitrary binary N<=C, taking `exp(o(L))`
time including all preprocessing, would give an exact subexponential physical
counter. It need not output any orbit state or support random access.

`interval_reduction.py` implements only the reduction. Its fast counting
oracles are **not supplied**. The tests use explicit predecessor sets as a
deliberately slow oracle. Replacing the original problem with an equally hard
oracle is not itself an algorithmic advance; the value is specifying exactly
what an aggregate-counting route must deliver.

This also narrows the interpretation of ledger §§48 and 55. The unique-marker
theorem excludes small deterministic quotients preserving the full future
marker sequence. It does not exclude compressed sets of phases and exact
cardinality operations. Nor does it prove a time lower bound. The state itself
already has an O(L)-bit combinatorial encoding; injectivity alone is not the
missing feature.

## 2. An executable compiler candidate

Use binary coordinate variables for each `a_i`, with `b=ceil(log2(L+1))` bits
per coordinate. The Catalan domain is constructed by a dynamic program over
coordinate index and cumulative mass, not by enumerating states. Boolean
ripple-carry gates implement a sweep. All invalid encodings map to zero, an
absorbing state that cannot reach R. On the valid domain this is exactly A.

Let `F_k=A^(2^k)` and let `Q_k` be the characteristic function of `P_(2^k)`.
Simultaneous Boolean substitution gives

\[
F_{k+1}=F_k\circ F_k,\qquad
Q_{k+1}=Q_k\lor(Q_k\circ F_k).
\]

These are exact identities. Only O(L) doublings are needed before a full
canonical cycle is covered. **The number of doublings is not the running
time:** construction and intermediate expression sizes are the hard part.

Two implementations are included:

* `symbolic.py` finds a horizon with `Q_k(A R)=true`, then uses the predicates
  and powers for a binary search for the first return. It evaluates the
  midpoint with the retained powers.
* `aggregate.py` stops at the same condition and obtains p by integer model
  counting of `Q_k`. It skips construction of the final unused global power;
  earlier powers suffice for its midpoint query. This implementation still
  uses state access for the midpoint, unlike the abstract three-count interface.

The stopping condition is exact: the first visit to R starting at A R occurs
at time `p-1`, so `Q_k(A R)` holds iff `2^k>=p`. At that point `P_(2^k)` is
exactly the canonical orbit. An equivalent completion certificate is
`Q_k composed with A = Q_k`; tests check this too. An arbitrary invariant set
containing R is not sufficient, because it can contain other cycles. The
construction by predecessor intervals is what excludes them.

The aggregate model counter uses Python integers, including skipped BDD
levels and complemented edges, so it does not introduce floating-point count
rounding. The production symbolic construction never calls the enumerator or
reference orbit counter.

## 3. Experiment and limits [V]

Environment: CPython 3.14.7, `dd==0.6.0`, pure Python `dd.autoref`, fixed variable
order. `uv.lock` records dependencies. Each symbolic subprocess had a
20-second wall limit and a 1 GiB virtual-address-space limit. These limits are
experimental stopping rules, not mathematical bounds. Some independent runs
overlapped; the timings are exploratory, not isolated performance benchmarks.

The full-power experiment tested lengths 5–12 under three orders:
coordinate-major from left to right, coordinate-major from right to left, and
bit-plane-major. Bits within a coordinate are least-significant first.

Completed left-to-right coordinate-order cases:

| L | p | Full-power retained manager nodes | Final interval nodes | Full-power wall seconds | Aggregate wall seconds |
|---|---:|---:|---:|---:|---:|
| 5 | 13 | 756 | 56 | 0.191 | 0.196 |
| 6 | 14 | 2,110 | 79 | 0.293 | 0.262 |
| 7 | 28 | 6,966 | 148 | 1.123 | 0.730 |
| 8 | 30 | 24,405 | 235 | 8.301 | 4.365 |

All three orders completed through length 8 with correct answers. None
completed length 9 or higher under these limits. Some timed out; others raised
MemoryError. The scalar reference takes roughly 10–90 microseconds over this
small measured range; this comparison includes neither optimized SIMD nor
large-L asymptotics. There is no practical speedup here.

`manager_nodes` is sampled after garbage collection and includes all retained
power history and predicates. It is not peak temporary allocation.
`power_dag_sum` in the raw records is the sum of individual output-root DAG
sizes, **not** the number of distinct shared nodes. Timeout cases record only
completed stages. A small last recorded graph does not mean the failed
composition stayed small.

### Construction control: eliminate invalid encodings earlier

The initial compiler masks outputs after constructing the sweep. A control
version masks input coordinates before every sweep circuit is assembled.
All invalid inputs then remain zero throughout the circuit. The two methods
produce identical total Boolean transition functions; this is checked by
cross-manager BDD equality, not merely sampled states.

Early masking improves the bit-plane case: length 9 advances past
initialization instead of exhausting memory there. But it still times out;
both tested orders fail at length 10 with MemoryError. At length 8, completed
aggregate diagrams have the same retained sizes as before. This control fixes
one avoidable source of construction cost but does not rescue the route.

The aggregate optimization reduces retained nodes at L=8 from 24,405 to
18,519, and avoids one expensive squaring. The interval predicate has just
235 nodes, while its final global power has summed output DAG size 13,898.
This localizes the observed cost to compiling global transitions rather than
the final scalar/model count. It does not establish a lower bound on future
query-specific compilers.

Raw data and reproduction commands:

```sh
uv run python benchmark.py --max-n 12 --timeout 20 > results/round35-bdd.jsonl
uv run python benchmark.py --algorithm aggregate --min-n 5 --max-n 9 \
  --orders coordinate --timeout 20 > results/round35-aggregate.jsonl
uv run python benchmark.py --algorithm aggregate --min-n 8 --max-n 10 \
  --orders coordinate bitplane --mask-early --timeout 20 \
  > results/round35-early-mask.jsonl
```

The first recorded run predates addition of the runner's explicit algorithm
and mask metadata fields; its default is symbolic with late masking.

## 4. Validation

Run `uv run pytest -q -W error`: **79 tests passed**, with warnings treated as
errors. Tests cover:

* exhaustive Catalan permutation checks through L=7;
* every Catalan state through L=5, all three orders, powers 1,2,4,8,16,
  and their interval predicates, compared with scalar sweeps;
* every bit encoding through L=3, including invalid states;
* both exact counters through L=7, including both winner-bit outcomes;
* exact canonical-set membership and invariance after saturation;
* integer cardinality beyond 2^53, complements, and unused variables;
* exact equality of early- and late-masked sweep functions;
* the three-count reduction against explicit backward intervals through L=7.

Every successfully completed benchmark case is also checked against the
independent scalar counter. Physical pulse validation here is conditional on
the ledger's midpoint theorem; it does not simulate the Minecraft mechanism.

## 5. Decision for the next algorithmic round

**Do not pursue this fixed-order global BDD implementation as the lead route.**
Its current cost exceeds direct simulation even when the canonical period is
only 30–34. This is a negative result for the tested encoding, construction,
backend, orders, and resource limits. It is not proof of exponential BDD size,
and it does not rule out all decision diagrams or power grammars. Dynamic
reordering, compiled backends, and different encodings were not tested.

The surviving concrete target is a compiler for **rooted predecessor interval
sets or their cardinalities** that avoids building the global sweep powers.
It must include an exact rooted-reachability argument and a construction-cost
bound. Merely exhibiting a small final orbit set after enumerating p states,
or counting a convenient invariant superset, does not meet that target.

No further work on permanent-front or L=69 classification was undertaken:
neither currently supplies the missing compiler. Subexponential counting
remains the priority, and remains open.
