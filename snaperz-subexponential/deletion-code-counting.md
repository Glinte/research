# Exact counting in deletion-time coordinates

An erodible state x of width n has exactly n terminal deletion events
under G. Write their positive, strictly increasing times as C(x). This
is an injective coordinate system on the proved invariant domain E_n.
The last event is the erasure time H(x); it is not the ordinary period.

The [experimental counter](deletion_code_counter.py) uses these coordinates
for the complete canonical period and physical midpoint bit. Its initial
code is known without orbit traversal. Construction, auxiliary sweeps,
cache population, and coordinate arithmetic are all charged. The initial
implementation is correct but slower than the scalar counter on the larger
audited examples; no subexponential complexity claim is made.

## 1. Codes and exact tail composition

Let b(x) be one when G deletes a coordinate. G shifts the binary event
word left by one. A code determines its state uniquely by reversing its
finite event word from the empty state: an R step reverses as
`A^-1(y || 1)` and an S step as `A^-1(y)`. The latter is valid only when
the current y ends in zero. This proves injectivity but does not give a
fast decoder for long runs of S symbols.

For two Catalan states y,z, put y_t=G^t(y), z_0=z, and let b_t record
whether y_t loses a coordinate on its next step. Then

    z_(t+1) = G(1^b_t || z_t),
    G^t(y || z) = y_t || z_t.                                 (1)

If the swept y has final zero, its boundary gate is inert and the tail
takes an ordinary erasure step. If it has final one, remove that cell
from the retained prefix and treat it as a prepended one for the tail.
These are exactly the two cases of (1), including an empty tail. The
terminal deletion bit of the complete state is the tail's output bit.

In particular, to compute C(y || 1), drive an auxiliary state initially
equal to (1) with the arrival times C(y). A one is prepended at each
arrival; every step then applies G. Record its outgoing deletions. Once
the auxiliary state is empty, each future arrival passes through
immediately, so the untouched suffix of the driver code can be copied.
Call this exact insertion transformation P.

## 2. The closed sweep in code coordinates

If the first event time is greater than one, A(x)=G(x), so subtract one
from every code coordinate. If the first event time is one, remove that
event and subtract one from the remaining times to obtain C(G(x)); then

    C(A(x)) = P(C(G(x))).                                     (2)

Some repeated steps have immediate arithmetic shortcuts. A leading run
of S symbols can be removed at its length in physical time. Also

    P(S w) = R w.

The auxiliary state empties on the first, arrival-free step. Therefore a
closed code `R S^a R w` evolves to `R R w` in exactly a sweeps, all with
positive physical terminal coordinate. The implementation batches both
rules and records their exact clocks and terminal bits.

## 3. A canonical initial code and charged constructor

Define U_0=empty and U_(m+1)=A^-1(U_m || 1), the existing universal
terminal words. Then G(U_m)=U_(m-1), so

    C(U_n) = R^n = (1,2,...,n).

The previously proved terminal-cone identity gives U_n=A_n^(-n) R_n.
Thus counting the return of this known code gives p_n without first
constructing a root-orbit chart. To recover the midpoint terminal bit,
use phase `(n+p_n/2) mod p_n` relative to U_n. Every code step records
whether the ordinary image has terminal one; the clock segments therefore
supply epsilon and the full pulse formula.

Useful code controls are constructed recursively. Let D_m=C(1^m).
Then D_0 is empty and D_m=P(D_(m-1)). For n>=2,

    C(R_n) = (n-1) followed by (n-1)+D_(n-1).

All states in the initial root cone
`(n-t,1^t,0^(n-t-1))`, 0<=t<n-1, have that code with t subtracted.
Constructing D through width n-1 therefore supplies the required root
controls through width n. The universal words, root cones, and all-one
states are generated with polynomial bookkeeping; the cost of the P
calls that construct D is retained.

Additional code labels enter the cache only after actual unforced G
trajectories reach a known emptying state. A cached code allows a time
jump only if the endpoint code has an already constructed state, or if
the state empties before the next arrival. A detected repeated auxiliary
state permits a zero-deletion cycle jump after its cycle has actually
been traversed. These are charged cache operations, not free powers.

## 4. Two concrete limits of the initial evaluator

First, literal evaluation of every P call cannot improve the asymptotic
time through coordinate conversion alone. At a closed step whose first
event is R, let the resulting code's first R occur at time tau. The next
closed R event is tau sweeps later. The auxiliary evaluation must run at
least until its first outgoing deletion, at time tau. Summing around the
canonical cycle gives at least p_n auxiliary steps for an unbatched
literal insertion evaluator. This statement does not cover the arithmetic
run batches or additional proved time-jump rules.

Second, intermediate auxiliary states need not be erodible, even on a
canonical example. At width eight, the root's phase-six state is
`(2,1,1,1,1,1,1,0)`; its next image is the all-one state. The driver for
the insertion calculation is

    C(1^7) = (1,2,3,6,7,8,9).

At auxiliary time six, the queue is `(3,0,2,0,0)`, a shielded width-five
state. Later arrivals at times seven, eight, and nine release it, and
the complete calculation terminates. An internal model retaining only
finite deletion codes would lose the necessary shielded state and phase.

## 5. Validation and next experiment

Five tests cover the exact driven-tail identity with arbitrary small
Catalan tails; independently simulated codes and insertion outputs; the
canonical shielded-queue witness; complete periods, midpoint bits, and
pulse counts; and the literal-work bound and budget behavior.

The initial cache implementation reproduces all counts through width 36
and selected larger controls. At width 35 it performs 196877 literal
auxiliary steps and stores 188880 code states, versus physical period
201661. At width 50 it performs 439920 literal auxiliary steps and stores
438669 code states, versus period 439822. This remains near orbit-sized
work and storage, and is slower than scalar simulation in these tests.

## 6. A proved separation rule with an arithmetic clock

Suppose a valid full code begins with a complete code c=C(u) of width k,
followed by later events whose first time is e. Let u's ordinary cycle
have period p and maximum erasure time

    M = max_(v on that cycle) H(v).

If L is a positive multiple of p and `L<=e-M-1`, then **L ordinary sweeps
leave the first k code coordinates unchanged and subtract L from every
later coordinate**. The physical terminal bits repeat the known terminal
word of u's cycle, starting at u's phase.

Here is the one-step argument. For a leading S, both the small code and
the full code simply shift by one. For a leading R, apply P to the
remaining small code and the later event times decreased by one. The
auxiliary process driven only by the small code has emptied by H(Au):
its emptying step is one of its outgoing deletion events. If
`e-1>H(Au)`, the extra arrivals start after it is empty and are copied
unchanged. Hence the new full code consists of C(Au) followed by the
later times decreased by one.

During the proposed L-step jump, the next later time before step j+1 is
e-j, for 0<=j<L. The bound on L gives `e-j>=M+2`, so the one-step
condition holds throughout. After a whole number of prefix periods the
small code returns to c. This proves the endpoint, elapsed clock, and
terminal readout without evaluating the skipped full states.

The canonical marker cannot be missed inside the jump. A width-k code
has H>=k, so before the final step the next later event is at least k+2;
the marker R^n would require that event at k+1. A marker at the jump's
endpoint is checked normally.

The [prefix catalogue](deletion_prefix_cycles.py) constructs every
erodible state and cycle through a supplied width b. It charges full-domain
classification, code extraction, ordinary cycle sweeps, and stored codes.
Only exact membership in this constructed catalogue permits a jump. A
bound b=O(log n) keeps the catalogue polynomial in n, since C_b<=4^b;
this observation does not bound the rest of the counter's work.

This is an actual conditional long-time identity in the new coordinates.
It is not reuse of identical full states: the later deletion times change
by a potentially large arithmetic offset. It also does not require the
universal powered operator excluded by the preceding spatial-rank theorem.

## 7. Full-cost results: the auxiliary evaluator remains the bottleneck

The saved [audit](results/deletion-code-counting.json) independently checks
periods, midpoint bits, and pulse counts at widths 1--36, 40, and 50, with
and without prefix cycles through width eight. The relevant work is:

| Width | Physical period | Code actions before | Actions with prefix cycles | Literal auxiliary steps | Cached code states |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 18 | 468 | 436 | 5 | 447 | 603 |
| 28 | 7520 | 156 | 130 | 7091 | 7466 |
| 35 | 201661 | 43484 | 1560 | 196877 | 188880 |
| 40 | 21606 | 1216 | 574 | 16314 | 15208 |
| 50 | 439822 | 143344 | 32 | 439920 | 438669 |

The auxiliary work and code-cache sizes are unchanged by these prefix
macros on these examples. At width 50, constructing the universal controls
uses only 1909 of the 439920 auxiliary steps; most work occurs in later
insertion evaluations. The width-eight prefix catalogue costs another
24626 literal gates. Raising its bound to twelve costs 4521712 gates,
still leaves the same width-50 auxiliary work, and still takes 32 outer
actions. At width 35 it reduces outer actions further to 576, without
reducing the auxiliary trajectory construction.

Thus the outer code dynamics can skip substantial physical time, but the
implemented insertion evaluator reconstructs much of that time internally.
The larger cases remain slower than scalar simulation. A genuine speedup
requires a faster or lazy auxiliary evaluator, or another proved rule
that avoids those erasure trajectories. Increasing the prefix catalogue
alone is not supported by this experiment.

Seven tests now include exhaustive small separated-prefix jumps checked
against literal full-state evolution, including every skipped terminal
bit, and canonical midpoint checks using periodic clock segments.

```sh
python -m unittest test_deletion_code_counter
python deletion_code_audit.py results/deletion-code-counting.json
```

No subexponential counter has been established. The separation theorem
is a reusable exact rule; the measured total constructor and evaluation
costs remain the success criterion.

## 8. Lazy evaluation follow-up

The [lazy counter and queue-composition audit](lazy-deletion-counting.md)
now tests the proposed evaluator change. It substantially reduces code
storage in the larger controls, while retaining near-period auxiliary
work: width 50 takes 441312 literal steps, and three waits for a first
deletion account for 98.6% of them. An exact driven-queue cascade law
permits balanced splitting. Splitting only unforced eroders reduces
literal gates, but splitting every driven queue expands the stream graph
to 533486 nodes. Neither gives a runtime win over scalar counting in
the larger controls. The next bottleneck is a proved long-time rule for
these waits or a compressed cascade evaluation, rather than laziness alone.
