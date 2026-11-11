# Inverse block counting: exact clocks, but no hidden time saving

**Result.** An exact counter can skip intervals in which a balanced
prefix evolves independently of a small suffix. It recovers the complete
canonical period and midpoint bit. Its recursive work obeys the identity

    literal inverse sweeps + reused cached clock
      = primitive period + midpoint replay.                    (1)

Catalogue construction is additional work. Without memoization, the
algorithm performs exactly as many literal inverse sweeps as the elapsed
time it accounts for, although many sweeps use smaller states. This
rules out an asymptotic time saving from this form of recursive block
delegation alone. A supplied algebraic long-time rule, sufficiently large
proved cache reuse, or a different counting mechanism would be needed.
No exponential growth assumption about the canonical period is made.

The later [surplus-prefix implementation](surplus_silence_counting.py)
removes the requirement that a cut be balanced. Its exact extension and
section-marker counting argument are given below. This enlarges the
opportunities for memoization; it does not remove clock conservation or
establish an asymptotic bound on the number of different prefix queries.

There is also an exact scalar fibre rule covering many section targets.
At width 50 it proves 71669 of 71672 clocks, but the three exceptions
account for 296356 of 439822 physical sweeps. High query coverage does
not establish a useful solution to the long-wait problem.

The later [uniform section sampler](section-return-sampling.md) constructs
exact generic return labels in linear expected coordinate work, and
can condition on at least three trailing ones to remove inverse clocks
one and two. Its average is over the full section, not the canonical
orbit. It supplies counterexample data without a Catalan catalogue;
the expensive canonical cases below remain separate required controls.

## 1. Independent inverse evolution before a prefix wakes

Write I=A^-1. Suppose x=u||v is a balanced Catalan concatenation and
u_last=0. An inverse sweep processes v before its boundary with u. The
boundary gate has left argument zero and is therefore inert. Hence

    I(u||v)=I(u)||I(v).

If p is the first positive inverse time at which u has terminal one,
then for every 0<=t<=p,

    I^t(u||v)=I^t(u)||I^t(v).                                (2)

The endpoint t=p is included: its boundary gate saw terminal zero at
time p-1. The next sweep may interact and is not covered by (2).

For a suffix of width at most b, enumerate its complete inverse cycle.
This gives exact powers by reduction modulo the cycle length, and its
next terminal-one time, if any. Across all suffixes up to width b the
catalogue has at most sum_(j<=b) C_j states; b=O(log n) permits polynomial
catalogue size. Construction, retained states, and coordinates are charged.

To find a first inverse event of the whole state, recursively query the
prefix up to the earlier of its event and the suffix's next event. If
the suffix has no event, query the prefix with the caller's remaining
budget, or without a time bound. A bounded query returns the exact state
at its bound even when no event occurs. If the prefix wakes first, apply
the next interacting step or find another justified cut.

Unbounded prefix queries in the canonical counter are finite. Every
canonical state is erodible, and every balanced prefix of an erodible
state is erodible by [prefix monotonicity](eroding-prefix-invariant.md).
Its ordinary cycle consequently meets the terminal-one section in both
time directions. The implementation also has an explicit inverse-sweep budget;
exhausting it returns no claimed count.

## 2. Why the jumps preserve the complete count

Start at R_n and iterate inverse jumps until its first return. During
every jump justified by (2), the chosen proper balanced cut survives.
R_n has no proper nonempty balanced prefix, so it cannot occur inside
the skipped interval. Literal steps handle states without a usable cut.
The first detected root return is therefore the primitive period p.

For even p, replay exactly p/2 inverse steps using the same bounded
queries. On the root cycle, I^(p/2)R_n=A^(p/2)R_n, so the terminal bit
is the required physical midpoint epsilon. For odd p set epsilon=0.
The pulse count is `(1+epsilon)p-n+1`.

This is a complete counter interface. It does not assume a known period,
discard midpoint work, or charge only the number of outer jumps. The
reported event cache is built from scratch for each width and block cap.

## 3. An exact easy scalar rule, and its expensive exceptions

Let y be a terminal-one section target. Its full endpoint fibre size
q(y) is the preceding inverse section gap. Let L be its maximal trailing
run of ones.

* Width one has q=1.
* If L=1, the final inverse gate is `(0,1)` and q=1.
* For L>=2, write y=u||1^L. Always q>=2L-2, with equality if and
  only if u is empty or `(I^j u)_last=0` for 0<=j<=L-2.

For the last claim, (2) gives

    I^(L-1)y=I^(L-1)(u)||R_L.

There is no section hit in those L-1 inverse sweeps. The root-append
identity, with B(v)=I(v||1), then gives

    I^j(v||R_L)=B^j(v)||R_(L-j), 0<=j<=L-1.

Its last cell is zero until j=L-1, when it becomes one. The preceding
section is thus exactly 2L-2 steps before y. Maximality of L ensures
u_last=0 when u is nonempty, so at most L-2 inverse prefix steps need
checking. In particular **every target ending in exactly two ones has
fibre size two**, and q(1^n)=2n-2 for n>=2.

The [necessary-condition proof](scalar-fibre-polynomial.md) tracks the
suffix mass lost across its left boundary. After L-1 inverse sweeps it
is a single pile of size L-r, where r counts boundary extractions.
If r>0, this deficient root cannot produce a terminal one in the next
L-1 sweeps; boundary influence travels right by at most one cell per
sweep. Thus failure of the prefix test proves q>2L-2. The implementation
still returns None because it has not computed that larger clock.

A charged literal canonical lap measures both successful queries and
the physical clock mass they represent:

| Width | Section queries | Unresolved queries | Clock in unresolved queries | Full period |
| --- | ---: | ---: | ---: | ---: |
| 16 | 2 | 1 | 436 | 466 |
| 20 | 73 | 0 | 0 | 470 |
| 28 | 78 | 1 | 6626 | 7520 |
| 35 | 56320 | 93 | 116359 | 201661 |
| 40 | 608 | 119 | 18896 | 21606 |
| 50 | 71672 | 3 | 296356 | 439822 |

At width 50 the unresolved clocks are **293552, 1402, 1402**. Their full
canonical target states and phases from the all-one state are saved in
the [audit](results/inverse-silence-counting.json). The easy rule covers
about 99.996% of queries but only 32.6% of physical time. Feature evaluation
uses 34 inverse prefix sweeps and 1398 gates there; obtaining the reference
labels still requires the separately charged full lap.

The largest target is exactly the pre-deletion endpoint of the previously
saved width-50 lazy job. That job reaches the preceding section in 205
inverse sweeps, independently checked here, and
`205+293347=293552`. The new scalar formulation therefore exposes the
same dominant canonical wait. The source artifact's hash, endpoint
comparison, and 205-sweep verification are retained in the audit.

For learning, report coverage of these expensive waits separately from
unweighted accuracy. Any proposed scalar rule must be exact or lead to
an exact conjecture, and a complete counter still needs endpoints or a
proved aggregate substitute, plus a bound on iteration work.

## 4. Clock conservation for recursive delegation

Consider the computation forest of the root lap and midpoint replay.
Each outer operation accounts for an elapsed interval of length d.
An uncached block jump obtains d by recursively advancing a prefix for
the same elapsed time. Its recursive children partition that interval.
Leaves are of two kinds:

* A literal inverse sweep accounts for one unit.
* Reusing a cached exact event accounts for its stored duration d.

Summing leaf weights proves (1). Cached jobs constructed during earlier
root/replay intervals are already charged there. Nested reuse is handled
by the same sum. Small-suffix cycle construction is outside this forest
and adds work; it does not supply an uncharged prefix clock.

This argument permits adaptive cuts, arbitrary suffix catalogue sizes,
and exact bounded queries. It is not specific to the largest-suffix
heuristic in the implementation. With no cache, the literal leaf count
is exactly p plus the midpoint replay, so reducing widths inside the
recursion can save at most a polynomial gate factor over direct simulation.

More generally, if every noncached leaf is an analytic rule advancing at
most P(n) time units and requiring at least one operation, then without
reuse the number of leaf operations is at least p/P(n). Adding only
polynomial-length local rules cannot change the subexponential status
of direct orbit traversal. The easy rule above advances at most 2n-2.
This is a bound relative to p, not a proof that p grows exponentially.

Memoization is an escape from this accounting obstruction. To obtain a
subexponential counter when p is larger, it would have to cover almost
all elapsed clock while constructing and storing only subexponentially
many distinct jobs. Neither that bound nor an algebraic long-time jump
is supplied here. Small numbers of outer operations alone are insufficient.

## 5. Full-counter measurements

At width 50, the period plus midpoint replay is 659733. The audit records:

| Suffix cap b | Outer lap operations | Literal inverse sweeps | Reused cached clock | Catalogue sweeps | Seconds |
| --- | ---: | ---: | ---: | ---: | ---: |
| 2 | 296494 | 588065 | 71668 | 2 | 2.27 |
| 4 | 296494 | 588060 | 71673 | 8 | 2.49 |
| 8 | 296433 | 587828 | 71905 | 126 | 2.58 |
| 10 | 296214 | 587566 | 72167 | 488 | 2.69 |

Every literal/reused pair sums to 659733. The optimized forward scalar
baseline uses 659733 sweeps and about 1.21 seconds in the same audit.
The b=10 variant uses 27638124 gate evaluations versus 32326917 for that
baseline, but tuple allocation, cut searches, and recursion cost time.
These timings compare the implemented counters, not isolated mathematical
gate costs.

Storage also depends strongly on the cut choice. The b=4 run retains
23800 event entries containing 2093400 state coordinates; b=10 retains
198 entries and 11784 coordinates. A small suffix catalogue does not
bound the event cache. No tested larger control beats the scalar baseline.

[inverse_silence_counting.py](inverse_silence_counting.py) supplies the
counter, bounded event queries, scalar rule, and explicit sweep budget.
[inverse_silence_audit.py](inverse_silence_audit.py) verifies small counts
with and without memoization, compares five suffix caps at six larger
widths, and saves time-weighted scalar coverage. Four focused tests check
complete counts and clock conservation, bounded events including shielded
inputs, the scalar rule against full small endpoint fibres, and budget
behavior. They also link the largest scalar exception to the earlier
canonical-derived lazy job without replaying that job's entire long wait.

```sh
python inverse_silence_audit.py results/inverse-silence-counting.json
python -m unittest test_inverse_silence_counting
```

The next useful target is a proved unbounded-time scalar or endpoint
rule on the saved expensive queries, or an aggregate method that avoids
their individual evaluation. Repeating the same prefix delegation with
larger local catalogues has no demonstrated asymptotic mechanism.

## 6. Exact extension to surplus prefixes and deficient suffixes

The balanced hypothesis in (2) is unnecessary. Let u and v be any
nonempty nonnegative words, with u_last=0. The inverse boundary gate
still does nothing, so

    I(u||v)=I(u)||I(v).

If d is the first positive time with `(I^d u)_last>0`, this remains true
through and including time d. The event must test **positive**, not
equal to one: an unbalanced prefix may end with several units. If no
such event exists, the identity holds forever. A caller with a finite
horizon only needs the identity up to that horizon.

There is one further fixed-boundary case. The inverse pair gate fixes
exactly the inputs with left value zero, and `(1,0)`. The first coordinate
of a standalone inverse-evolved word stays zero if it is initially zero,
and stays positive otherwise. Consequently, when v_0=0, the same product
identity remains valid until the first time the prefix terminal value
is at least two. Its endpoint is included, just as for the zero boundary.
When v_0>0, the threshold remains one. These are all fixed inputs of the
boundary gate; there is no other inert case to add by changing the cut
selection heuristic.

The [generalized counter](surplus_silence_counting.py) chooses inert cuts
before suffixes of width at most b and mass at most B. It enumerates
only encountered complete suffix cycles, then recurses on the prefix
up to the earlier of its required boundary event and the suffix's
requested terminal event. Queries carry threshold one or two, and the
cache key includes it. The thresholds cannot share a cache entry: `(1,1)`
has a positive terminal event after two inverse steps but never has
terminal value two. Arbitrary nonnegative fixed-mass words
are permuted by each inverse gate, so these cycles are well-defined even
outside the Catalan domain. The table can contain at most

    sum_(j=1)^b binomial(B+j,j) = binomial(B+b+1,b)-1

states. Taking B=b gives O(4^b) states, hence polynomial catalogue size
for b=O(log n). This counts all weak compositions of mass at most B,
not only balanced Catalan suffixes. Constructor sweeps, stored
coordinates, recursive calls, input checks, and cut searches are charged.

For a finite-event input, an unlimited recursive prefix request remains
finite. Such a request occurs only when the standalone suffix has no
event at the requested threshold. If the prefix boundary stayed inert
forever too, the whole state would have no
event, contradicting the caller's promise. Bounded requests need no
erodibility assumption. An explicit work cap reports failure without
claiming an event time or count.

### The return marker must change

An unbalanced jump can pass through R_n: its suffix may be all zero
throughout the interval. The balanced-cut root-exclusion argument no
longer applies. Instead, start at the known canonical state `M=1^n`,
which equals `A^(n-1) R_n`, and repeatedly request the next positive
terminal event. Every interval has terminal zero strictly before its
endpoint, so it cannot hide M. The first observed return to M is the
primitive period p.

For even p, the physical midpoint is reached from M after

    t_mid = (n-1+p/2) mod p

inverse sweeps. A bounded replay supplies its terminal bit epsilon.
Odd periods use epsilon=0. Thus the same exact pulse formula is recovered,
including cases where t_mid=0. No period is supplied to the constructor;
the formula is used only after the first section-marker return is found.

The elapsed-work ledger remains

    literal sweeps + reused cached clock = p + t_mid,

with the midpoint term zero for odd p and catalogue construction extra.
Without memoization every unit of physical elapsed time is still
represented by one literal leaf sweep, possibly at a smaller width.
Allowing surplus prefixes alone does not bypass this obstruction. Any
improvement must come from reusable exact prefix events or a new
analytic leaf. No bound on event-cache size or subexponential total
work is proved by the small suffix-catalogue bound.

Six tests independently check all bounded events on small arbitrary
nonnegative words, the unbalanced boundary identity, complete canonical
counts through width eighteen, the shifted midpoint, positive-versus-one
and overflow events, both fixed-boundary cases, cold-cache clock accounting,
and budget failure. Setting `allow_unit_boundary=False` retains the
zero-boundary-only extension as an audit control.

```sh
python -m unittest test_surplus_silence_counting
```

## 7. Cold-cache surplus audit: less gate work, more total overhead

The [audit](results/surplus-silence-counting.json) computes the three saved
width-50 scalar exceptions from their actual ordered states. It first
replays their 5/9/9 timer-normalization steps, checking that none has an
earlier terminal event. Independent literal queries then verify the
remaining clocks 293547/1393/1393 and the exact endpoints. Adding the
normalization recovers the original 293552/1402/1402 clocks. No reference
clock or endpoint is supplied to the generalized solver.

The largest normalized query starts with an empty cache for every row:

| b=B | Boundary rule | Literal leaf sweeps | Catalogue sweeps | Total inverse gates | Event-cache entries | Seconds |
| ---: | --- | ---: | ---: | ---: | ---: | ---: |
| -- | Literal reference | 293,547 | 0 | 14,383,803 | 0 | 0.892 |
| 4 | Zero only | 293,330 | 40 | 11,424,272 | 262,451 | 3.292 |
| 4 | All inert pairs | 293,364 | 46 | 10,952,162 | 214,173 | 2.820 |
| 8 | Zero only | 200,568 | 2,002 | 5,387,719 | 269,069 | 3.559 |
| 8 | All inert pairs | 208,164 | 2,266 | 5,347,863 | 246,278 | 3.437 |
| 10 | Zero only | 125,914 | 12,804 | 2,828,737 | 177,301 | 2.483 |
| 10 | All inert pairs | 128,973 | 14,172 | 2,794,107 | 176,603 | 2.629 |
| 12 | Zero only | 96,075 | 73,790 | 2,432,273 | 140,388 | 2.455 |
| 12 | All inert pairs | 97,060 | 81,534 | 2,446,835 | 146,021 | 2.727 |

Allowing `(1,0)` makes more cuts valid, but does not guarantee better
reuse: the greedy cut choice changes which prefix queries are constructed.
At b=12, zero-boundary recursion reuses a 56715-step event at prefix
width 39 and mass 40; the all-inert variant reuses the related 56714-step
overflow event at width 38 and mass 40. These are actual constructed
events. The audit separately replays the largest reused event of every
distinct tested case, checking its first-event property and endpoint.
Sixteen distinct checks cost 233011 sweeps and 8820640 gates; this is
verification work, separate from constructor performance.

The two smaller normalized jobs are also correct, but their b=10
catalogue construction costs 6166--7386 sweeps for a 1393-step query.
In the all-inert cases, even total gate work slightly exceeds literal
evaluation. A single warm full-input hit is included as a scope control:
once the entire hard query is solved, replaying that same query needs no
new sweep. That hit is explicitly excluded from the cold result and is
not a method for constructing the answer.

### Complete period, midpoint, and pulse counts

Thirty-six cold small configurations (widths 1--18, with and without
memoization) agree with independent forward counts. Six larger runs also
agree on period, epsilon, and pulses. With both inert boundary cases:

| Width | b=B | Literal leaves | Catalogue sweeps | Total inverse gates | Seconds | Scalar seconds |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 16 | 8 | 140 | 477 | 3,317 | 0.002 | <0.001 |
| 28 | 8 | 4,647 | 1,862 | 85,774 | 0.067 | 0.012 |
| 35 | 8 | 83,269 | 21,138 | 1,485,228 | 2.155 | 0.273 |
| 35 | 12 | 45,841 | 981,682 | 9,613,726 | 4.015 | 0.273 |
| 50 | 8 | 336,530 | 2,266 | 8,462,841 | 6.603 | 1.187 |
| 50 | 12 | 167,597 | 86,420 | 3,762,689 | 6.543 | 1.187 |

At width 50, p=439822, epsilon=0, and the exact pulse count is 439773.
The midpoint is at inverse phase 219960 from the all-one marker, so the
clock ledger accounts for 659782 steps. The b=12 run stores 330716 event
entries and 86420 suffix states, representing 21752560 retained state
coordinates. It makes 902106 event calls and checks 11313586 cut candidates.
Those costs explain why a large reduction from the scalar reference's
32326917 gates does not translate to lower wall time. Retained coordinates
are logical table entries, not a measured heap-byte count.

At width 35, increasing b from eight to twelve makes catalogue work
dominate and raises gate work above the scalar baseline's 6856474 gates.
These are single-run timings in the recorded environment, not a statistical
benchmark or an asymptotic estimate. The implementation has not beaten
the scalar counter in the tested larger cases.

### Consequence for the next construction

The silence identity now covers both fixed inputs of the inverse
boundary gate, arbitrary nonnegative prefix masses, and both required
event thresholds. A learned choice among these cuts can change work and
reuse but cannot defeat the elapsed-time ledger by itself. With no
memoization, the generalized scheme still has one literal leaf per unit
of represented time. More generally, if every uncached analytic leaf
advances at most H(n), at least `(elapsed-reused_clock)/H(n)` such leaves
are required. Subexponential H(n) cannot remove an exponential traversal
without sufficiently large justified reuse or another global mechanism.

The actual large cached events are a positive control for sharing between
different full states. They do not prove that enough such sharing persists
at larger widths, and a polynomial suffix catalogue does not bound the
much larger prefix-event cache. Further larger-cap sweeps alone are not
the next asymptotic mechanism. The remaining task is to derive a new
clock rule, bound substantial reuse, or avoid enumerating individual
section events in the complete count.

```sh
python surplus_silence_audit.py results/surplus-silence-counting.json
```
