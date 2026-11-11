# A synchronized cycle of erasure completions

Let H(x) be the erasure time of an erodible Catalan state, and define

    B(x)=A^H(x)(x).

B retains the full ordinary state at the instant its eroding prefix
has emptied. It does not return the empty erasure endpoint. The
completion clock H(x) and the number of terminal-one visits during
that ordinary interval are additional outputs of a weighted B query.

**Theorem.** On the canonical width-n orbit, B has exactly one directed
cycle. If a=B(R_n), then a is on that cycle, and one primitive B lap
from a has total ordinary elapsed time exactly p_n. Its terminal-one
count is v_n. If q_n is the number of B steps on this cycle and k_n
is the number of positive erasure marginals, then

    q_n <= min(k_n, floor(p_n/n)).

Consequently a complete canonical counter needs one initial completion
query to obtain a, followed by q_n completion queries returning to a.
The initial query is construction work and is excluded from the period
and terminal-count readout. No test for positive marginal support, no
full positive-section chart, and no midpoint reconstruction is needed.

This is an exact change of counter interface. The literal implementation
still spends p_n+H(R_n) sweeps; no cheap B evaluator or subexponential
bound on q_n is supplied by the theorem.

## 1. The cyclic marker and the root synchronization

At ordinary state x, retain a nonempty balanced prefix by its length k.
After y=A(x), the [prefix marker law](erasure-front-counterexample.md)
updates it to

    k' = k-[y_(k-1)>0].

The prefix y[:k'] is exactly the erasure successor of x[:k]. If k'=0,
record a completion and reset k to n. The reset prefix is the entire
ordinary state. At every tick the retained prefix is therefore balanced,
and every interval between resets has endpoint B(x) and clock H(x).

At R_n the only nonempty balanced prefix is the whole state. Thus,
after any completion/reset at that tick, the marker must have k=n.
Every such lifted trajectory synchronizes at the root, regardless of
which canonical phase and full marker it started from.

Start at (R_n,n). After exactly p_n ordinary sweeps the lifted state is
again (R_n,n). Its primitive period is p_n because its ordinary-state
projection has primitive period p_n. The complete sequence of future
completion flags repeats with that period. The first completion occurs
at time h=H(R_n)>0, at a=B(R_n). Consequently a is a completion again
at time h+p_n, with the same subsequent marker evolution.

An earlier positive B return to a would be an earlier ordinary return
to a, contradicting primitivity of p_n. Therefore its first B lap has
clock p_n. It covers one ordinary lap, so its terminal count is v_n.
Every other full-marker start synchronizes at its next root visit and
then has the same future completions. Hence B has no other directed
cycle on the canonical orbit.

This argument does not assume that R_n itself is on the B cycle. The
initial jump to a removes that unnecessary obligation. It also covers
n=1, whose epsilon must still be handled separately as zero.

## 2. Completion phases are a nondecreasing map

Index an erodible ordinary cycle of period p by x_t=A^t x_0, and extend
H_t=H(x_t) periodically to integer t. The [marginal identity](erasure-marginal-clock.md)
gives the integer lift

    f(t)=t+H_t,
    f(t+1)-f(t)=omega(x_(t+1))>=0,
    f(t+p)=f(t)+p.

Thus completion phases form a nondecreasing map on a cyclically ordered
set. If the positive marginal support has size k, its image modulo p
has exactly k points: between positive jumps f is constant, and the
positive jumps sum to p. Their proper partial sums are strictly between
zero and p, so their image phases are distinct.

The B cycle lies in this image, proving q_n<=k_n on the canonical
orbit. Every completion clock is at least n, since erasure removes at
most one cell per tick, so q_n*n<=p_n as well. Its elapsed time p_n
implies that it visits its phases in ordinary
cyclic order. Each B clock therefore combines consecutive marginal
weights between two selected completion phases. The B cycle can omit
some of the image points; the smaller support is not generally a
permutation under B.

This gives a second interpretation of the positive-delay formula:
completion jumps group its contributions into an actual timed return
cycle. Unlike individual marginal weights, each H(x) on this B cycle
is the elapsed time of its corresponding ordinary interval.

## 3. Canonical scope and the remaining construction problem

The synchronization uses the root and is essential. For a general
erodible ordinary cycle, a B lap can wind around it more than once.
For example x=(3,0,0,2,0) has ordinary period five and H(x)=10, so
B(x)=x but its one-step B cycle winds twice. The audit independently
checks both facts. No generic erodible-period counter may assume winding
one from the monotone-lift property alone.

A useful faster completion evaluator must output all of:

* the full state A^H(x)(x);
* the clock H(x);
* terminal-one visit parity during those H(x) ordinary sweeps.

Computing only the erasure clock is insufficient; erasure's empty
endpoint loses the ordinary state and terminal history. Nor may H(x)
or the ordinary power be treated as free. A recursive transformation
must close on the completion states it produces, with construction,
state size, and arithmetic costs included. The same-width hard residuals
from the preceding audit remain relevant controls.

The novelty relative to the marginal counter is the root synchronization
proof and an interface that constructs its own return cycle. The preceding
diagnostic needed a full lap to locate positive events and their parities.
The new interface does not need that support chart, but its current literal
evaluator still pays for every elapsed sweep.

## 4. Counter and full-cost verification

[erasure_completion_counter.py](erasure_completion_counter.py) implements
the literal completion query with one full ordinary state and one marker.
It sums terminal bits after each ordinary sweep, retains the complete
ordinary endpoint, and stops when the marker first reaches zero. No
erasure trajectory cache is needed. The complete counter constructs a,
then follows B until its first return to a, with one total sweep budget.
An incomplete query or counter produces no exact clock or pulse count.

Without an optional retained jump chart, working storage is
O(n log(n+1)+log(p_n+1)) bits. Literal work is p_n+H(R_n) ordinary
sweeps and the same number of marker updates, with n-1 gates per sweep.
A direct terminal-parity counter already uses only p_n sweeps, so the
new literal implementation is not an algorithmic speedup over that
baseline. Its purpose is to isolate the weighted completion operation
that a future transformation would need to accelerate.

Six new tests check completion endpoints against separate ordinary and
erasure evolution, canonical counts, all balanced-marker starts in
small canonical cycles, the winding-two witness, validation, and caps.
All 33 tests pass with the marginal, balanced-prefix, all-one-erasure,
and eroding-prefix suites.

The [charged audit](results/erasure-completion-counter.json) enumerates
all 23,713 Catalan states through width ten and checks the completion
graphs of all 117 erodible ordinary cycles. The monotone lift has exactly
as many image points as positive marginals. Each canonical completion
graph has one directed cycle with winding one and contains B(R_n).
General erodible examples can have two directed completion cycles, or
winding greater than one; the implementation does not assume otherwise.

Complete canonical counters at widths 1--40, 50, and 69 agree with an
independent in-place scalar counter and its midpoint epsilon definition.
The positive marginal counts below come from the separately hashed
earlier audit; none is assumed at width 69.

| n | p_n | Positive marginals | Completion cycle steps q_n | Initial H(R_n) |
| ---: | ---: | ---: | ---: | ---: |
| 16 | 466 | 2 | 2 | 38 |
| 25 | 3753 | 7 | 6 | 475 |
| 31 | 115318 | 45 | 42 | 481 |
| 35 | 201661 | 32 | 30 | 2357 |
| 50 | 439822 | 3 | 3 | 2372 |
| 69 | 1125011 | not computed | 3 | 439841 |

At width 50 the cycle clocks are 70,968, 366,482, and 2,372, with
terminal counts 35,374, 35,836, and 462. At width 69 they are 318,688,
366,482, and 439,841, with terminal counts 313,966, 204,472, and
273,110. Their sums give the exact period and terminal parity. All
source states and endpoints are retained for these controls.

Across the 42 canonical controls, the constructor uses 330 completion
queries: 42 seed queries and 288 cycle queries. It performs 3,616,993
sweeps and 185,577,550 gates, including 469,021 seed sweeps. The
separate scalar midpoint checks use 4,049,733 sweeps and 190,141,516
gates; independent erasure checks of the seed clocks add 469,021 sweeps
and 23,755,557 gates. These validation costs are separate from construction.
The full-domain graph audit and foreign witness also retain their work.

The root is observed on each saved completion cycle, but that stronger
claim is neither proved nor needed. The audit stores source and fixture
hashes. Reproduce it with:

```sh
python -m unittest test_erasure_completion_counter test_erasure_marginal_clock test_balanced_prefix_erasures test_all_one_erasure test_eroding_prefix
python erasure_completion_audit.py results/erasure-completion-counter.json
```
