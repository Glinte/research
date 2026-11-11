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
is the number of positive erasure marginals, then q_n<=k_n.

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
orbit. Its elapsed time p_n implies that it visits its phases in ordinary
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
An exact small witness and charged checks are recorded below when the
implementation audit is complete. No generic erodible-period counter
may assume winding one from the monotone-lift property alone.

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
