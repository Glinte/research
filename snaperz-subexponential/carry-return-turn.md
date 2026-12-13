# An arithmetic return by removing the first pile

Run B, the [inverse physical gates in increasing site order](carry-return-openings.md).
It has the ordinary packed period and terminal count. On the section

    X_R(a,b) = (a+R, 0^R, b),    a>=1,    (a,b) Catalan of width m,

the [certified arithmetic returns](arithmetic-induction-closure.md)
have a simple form in these coordinates. For the six pairs

    R           1    2    3    4    8     16
    L           1    2    1    6   16    436

compute

    y = B^L(a,b),
    (a',z) = Δ y,
    b' = B^(2R−2) z.                                             (1)

To compute Δ y, repeat y -> B(y−e_first) until its head first
vanishes, say after a' iterations. Take z to be the remaining
tail. In a Catalan input a' is twice the length of the initial
run of entries >=2, plus one if the following entry is one.

The **first positive return** goes to X_R(a',b') and takes
L+a'+2R−2 ticks. Thus the variable part is the **output** head.
All the operations are ordinary B sweeps on smaller words,
possibly following a unit removal. Section 2 gives the terminal
observations without reconstructing the larger state.

There is a useful identity even for **every** R>=1. Define

    W_0 = empty,     W_j = B^(-1)(W_(j−1) || 1).

At any W_R || y with y nonempty Catalan the same Δ and tail
power in (1) lead directly to X_R(a',b') in a'+2R−2 ticks.
Conversely this accounts for **every** state of the section.
At general R the time from O_R || v back to a W_R prefix
may include interactions and is not supplied by this identity.

## 1. The left prefix during the turn

Use K(u)=B(u)+e_last. All W_j are Catalan. The defining recursion
gives, for 1<=s<=R,

    K^s W_R = W_(R−s) || 2^s.                                  (2)

Indeed the newly exposed terminal singleton takes one unit from
the first two to its right, which in turn receives one from the
next two, and so on through the injected unit. When s>=R,
K^s W_R instead has head s−R+2 followed by R−1 twos.

After adjoining a zero, **exactly 2R−2 more B steps** take this
word to (R+s,0^R). Its last site stays zero throughout and no
earlier step is packed.

To verify this, start at that packed word, use C=B^(-1), and
put N=R+s. The first min(N−1,2R−2) steps send one unit right
from the head each time. After t such steps the tail has
floor(t/2) twos and a singleton if t is odd, padded with zeros.
This follows by applying the ordinary gates from right to left.
If N−1>=2R−2 this is already the claimed word at time 2R−2.
Otherwise at time N−1 the head is W_1. Inductively at time
N−2+k there is a prefix W_k followed by the same arrangement
of twos and an optional singleton of total N−k, with zero padding.
Indeed applying C to that right part leaves one at its front
and the arrangement of total N−k−1 after it. The remaining
gates apply C to W_k || 1 giving W_(k+1). This works through
k=R−s when the arrangement is s twos. The last site has
stayed zero, since

    k + ceil((N−k)/2) <= R    for k<=R−s.

No positive reverse time here gives the packed word. This also
proves that an arbitrary further suffix evolves independently by
B through these 2R−2 steps. In the B direction, a final zero
after a gate can only have been zero just before the next gate,
which is therefore idle.

## 2. Turning a suffix at any width R

The terminal site of B(W_R) is positive. Thus at W_R || y an
[independent transfer run](carry-return-openings.md#3-independent-powers-inside-a-run)
begins immediately, with exactly the a' steps of Δ. The endpoint
is K^(a') W_R || 0 || z. Section 1 completes the path, proving
the all-width identity. No earlier state on this path is in X_R.
At the start the head is at most R. During the transfers for
R>1 there is a positive site among sites 2 through R by (2),
and for R=1 the residual head is positive until the last transfer.
During the final steps use the nonreturn in Section 1.

Conversely Δ is a permutation on Catalan words. Given a',z,
start at 0 || z and apply v -> B^(-1)(v)+e_first exactly a'
times. Every new head is positive. Each inverse sweep preserves
a common lower bound on prefix excess, and adding a unit raises
that bound by one. The initial bound is −a' by the Catalan
condition on (a',z), so this recovers a Catalan input. The tail
power and its inverse preserve the same prefix bounds on z.
Thus each X_R has a unique such precursor. One can equivalently
recognize a W_R prefix by erasing one terminal site per tick
under B for R ticks on that isolated prefix, ending empty.

At any R the first return to X_R can therefore be found by
searching for the first W_R prefix after departure, then taking
the turn. Indeed every strict interior state of a turn has
mass greater than R on its first R sites. This rules out
O_R there and also rules out a second W_R. The first step
from X_R produces O_R, so a return cannot have its precursor
before that step.

For terminal visits, each transfer tick starting at a right
word v contributes its last entry, after which v becomes
B(v−e_first). During the last 2R−2 steps take the last entries
of z,Bz,...,B^(2R−3)z, or all zeroes when z is empty.

## 3. Reaching the turn

One B step from X_R(a,b) sends the excess through the R zeroes,
giving O_R || B(a,b). In each of the six listed cases,

    B^(L−1) O_R = W_R,
    B^j O_R has terminal zero for 1<=j<L.

These are finite equalities checked by the
[tests](carry_return_turn_test.py). Equivalently apply the
[retiming](carry-return-openings.md) to identify W_R with the
ordinary minimum eroder in the
[unimodal kernel](unimodal-return-kernels.md). Consequently
the first L ticks reach W_R || B^L(a,b), with head at most R
after each tick. Section 2 proves the first return. Their input
terminal observations are the last entries of (a,b), B(a,b),
..., B^(L−1)(a,b), except that the very first is zero for m=1.

The [counter](carry_return_turn.py) starts at (m,0,...,0),
includes each construction and accumulates the duration and
integer visit count. This realization still executes a number
of smaller sweeps proportional to the period at fixed R. It
does not yet give a subexponential ordinary counter.
