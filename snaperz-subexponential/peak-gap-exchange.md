# An exchange at any balanced cut, with a sharp test for its clock

Split an ordinary Catalan state as u followed by v, both nonempty
Catalan words. Put m=|u|. Let T be the first positive time when
**both** cuts m-1 and m are balanced, taking infinity if absent.
Equivalently the first m cells have mass m and their last entry
is one. This is a return when u ends in one.

The first run and next wait of the [erasure record](deletion-code-counting.md)
of u give a sharp lower bound and an exact test for equality.
A single head observation on v is the only suffix datum used by
that test. On equality the endpoint is an exchange of the same
kind as the [unimodal return](unimodal-return-kernels.md), now with
parameters varying between successive returns. This applies to
ordinary states, including the alternating even sectors.

## Formula

Write the erasure record of u as starting with L-1 zeros and r
ones, with r>=1 maximal. Thus the isolated sweep first reaches its
terminal one at time L. Write w for the remainder after these r
deletions, at time L+r-1. Let H be its first strictly positive
isolated terminal time, infinite for the empty word or a silent
one. Put

    (a,z) = A^(L-1) v,        d = 2r-1.

Then

    T >= L+2r-2+a,            equality iff a <= H-r.           (1)

When equality holds the new split is

    u' = A^(a+r-1) w || 1^r,
    v' = E(a, A^d z).                                         (2)

Here E(a,z) injects a times into the head of (0,z), each injection
being addition of one followed by an ordinary sweep. Read the
physical last coordinate at positive times of these three pieces
to count all visits through T.

* L-1 ordinary sweeps of v.
* d ordinary sweeps of z, treating an empty z as producing zeros.
* The a injection steps.

All costs, including finding L by ordinary sweep in the
[reference implementation](peak_gap_exchange.py), are real work.
The formula needs the next wait test on w only through time a+r-1.
An earlier hit certifies strict inequality and does not evaluate
the later return.

## Proof

During the first L-1 sweeps the left word and suffix run
independently, and cut m-1 is unbalanced. For the next r ticks,
the erasing left prefix supplies a new terminal one at every
step. In the full row each such one pulls the entire pile from
its right. After j of these ticks the physical decomposition is

    G^(L-1+j) u || (j+a) || 0^j || A^j z,      1 <= j <= r.

This follows by one boundary gate at each tick. Cut m has
surplus a throughout. At the end w is followed by a pile of
r+a, then r zeros and the evolved tail.

Measure further time from this last row. No mass can pass to
the right of cut m in the first r-1 ticks. The r initially empty
cells beginning immediately after the pile include the first cell
to the right of that cut. A particle travels at most one cell per
tick. Any one tick can reduce the surplus by at most one. Thus
at least r-1+a further ticks are needed, proving the lower bound.

Suppose w has no terminal hit through these further ticks. Its
boundary remains inert. The first r-1 pushes fill the chain up to
cut m with ones. At each subsequent push the incoming unit passes
through every existing one. Precisely a such pushes reach the
remaining suffix. At the last one the pile has fallen to one and
its next r-1 cells are still ones. This proves both simultaneous
contacts and (2), including the power r+(r-1)=d on z. Reading
the last cells of these three pieces proves the count.

Conversely, let H<=r-1+a. At tick H the first new left one pulls
the pile, interrupting the pushes. For H<=r-1 the existing chain
of H-1 ones followed by zeros makes no advance to the right in
this tick. Consequently the first possible positive transfer
across m is delayed past tick r. For H>=r the chain after the
pile up to m already consists of r-1 ones. With no injection, its
final gate cannot push a unit across m on that tick. Either way
one of the necessary a outward transfers in ticks r through r-1+a
is lost. This proves strictness.

In the native terminology of the
[paired particle blocks](cut-time-native-blocks.md), consider an
even m with u ending in one. The isolated return of particle m
starts with a primitive excursion of length L. On (1) with
equality, its continuation consists of r-1 falls, a suppressed
advances and r-1 rises. In particular a pair of suppressions
gives the head-two restriction of the exchange above. When r=m
there is no guard and the lower endpoint resets to all ones.

## All-one capacities at every width

For u equal to m ones the following table and rules compute
L, r, and the maximum a in (1). See `ones_guard` in the
[implementation](peak_gap_exchange.py).

For m outside multiples of 16, take r=1 at m=1 modulo four,
r=3 at m=3 modulo four, and otherwise r equal to the largest
power of two dividing m. Use L from the row of this r.

| r | 1 | 2 | 3 | 4 | 8 | 16 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| L(r) | 1 | 2 | 1 | 6 | 16 | 436 |

If m=r the capacity is infinite. Otherwise p=m-r is a positive
multiple of four. Take s the largest power of two dividing p,
capped at 16. The capacity is

    L(s) - L(r) - 2r + 1.

The remaining cases are

| m | L | r | Maximum a |
| --- | ---: | ---: | ---: |
| 16 | 436 | 16 | infinite |
| 32 | 436 | 8 | 1421 |
| 64 | 436 | 8 | 366325 |
| 16 modulo 32, m>=48 | 436 | 8 | 1 |
| 0 modulo 32, m>=96 | 436 | 8 | 4413 |

A capacity zero means every nonempty Catalan suffix fails the
equality test. All finite maxima that are positive can be attained
on a suitable suffix by invertibility of A.

For the all-width verification let W(m) be the first 4864 bits
of the erasure record of m ones, padded by zeros after extinction.
The [test](peak_gap_exchange_test.py) checks W(96)=W(128), both
having ones precisely at 436 through 443 and at 4864. By the
[terminal insertion rule](deletion-code-counting.md#1-codes-and-exact-tail-composition),
appending one is a deterministic function of this finite record
up to the same horizon. Hence W(m+32)=W(m) for every m>=96.
The test checks the displayed rules for m=1 through 127 by
ordinary sweeps and deletions. The only required wait beyond the
horizon is at m=64, checked separately up to and including the
next terminal at H=366333. This proves the classification.
The constructor then takes only O(log(m+1)) bit work.

Run `python3 -m unittest peak_gap_exchange_test` to check the
all-width certificate and replay the predicted equality and
strict cases directly at small widths.
