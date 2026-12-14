# Counting hits touching a right collision

At a nonhead site of the packed inverse lap use its
binary support S and plain left and right collision
masks A and C, taking exterior zeros. A drop is the
last tick of a run of A. Use one interval per drop,
starting just after the preceding drop and ending
at the current one. Take the initial gap cyclically.

Inside each interval count the ticks t satisfying
\[
           A(t)=1,\qquad C(t-1)=1\ \text{or}\ C(t)=1 .
\]
Write y for this count and x for the number of all
other ticks there. In particular x counts **all**
the ticks outside A and can include a single A hit.
Keep zero counts as letters.

**Theorem.** Take three separate words per site.

* The binary support S.
* The numerical list of x.
* The numerical list of y.

Their maximum factor ratio and the
[prediction score F](rank-flux-erasure.md) bound
each other polynomially with n. There are no labels
on any mask and no joint word in the score. The two
counts are observations from **both** incident masks.
This does not show that they are small given bounds
on the individual masks.

One can use only numerical lists instead. Replace S
by the three separate lists of

* D, the time from drop to drop,
* m, the occupied duration ending at the drop,
* a, the initial wait before the first A hit, or
  e, the empty length immediately before this
  occupied episode.

The choice of a or e may vary by site. One can
also give the plain mask A in place of D. The
[counting theorem](rank-product-windows.md) thus
applies with any of these choices and the two
additional verification costs there. Growth
estimates for the separate words remain open.

## Why these two counts suffice

Write b for the length of the A run ending at
a drop and \(R=e+a\) for the preceding zero length.
Use \(Q\) to denote a visible occupied episode
of duration greater than one. The key identities
are
\[
           y=bQ,\qquad x=R+1-Q,\qquad x+y=D.
\]

Indeed the A hits of an episode are consecutive,
with the right neighbor present on all but the last.
So a run of length at least two contributes every
hit and has Q one. For a single hit at t, the
[drop identity](rank-mask-marks.md#why-the-two-drops-work)
gives \(Q=C(t-1)\) since \(C(t)=0\). Thus every
A run contributes either all of its hits or none,
and zero contribution implies \(b=1\).

As usual call a grammar small if polynomial in n
and the given ratios, using the
[factor bounds](local-history.md#4-bounding-the-number-of-phrases).
In one direction F gives the list of \(R,a,b,Q\)
by the prediction theorem. Compute all the indicated
lists and expand S by binary doubling.

In the other direction the drops are exactly the
ends of occupied episodes. Thus S gives D, e and m.
Either A or S gives the same D by counting distances
between drops at grammar joins, with a rotation for
the first interval. All the lengths use \(O(n)\) bits.

Apply [addition](additive-history.md) to the three
separate lists \(x+y=D\). On the resulting joint
list use
\[
              Q=[y>0],\qquad b=\max(1,y),
              \qquad R=D-b.
\]
We have therefore recovered the collision mask
with Q on its runs at polynomial cost. In particular,
in the presence of D the two count lists are an
equivalent way of measuring the Q-labelled mask.
The fact that the counts are **separate** is
essential to the proposed test.

The [two-length theorem](rank-wait-two-lengths.md)
with Q supplied directly now gives F from the other
two lists. In brief, subtract the reflected gaps
from R to align a or e. Apply addition again to
\(a+b=m\), retaining R, to obtain \((R,a,b)\).
The two mask orientations separately give Q and
its reflected bit W. On positive waits they agree
and on zero waits Q just tests \(b>1\). This allows
the three-reading lemma to attach Q to the lengths.
There is no iteration through the width.

## A single binary word instead of the two counts

When the plain collision masks are among the observations
there is also a **binary** version. At every site keep
the occupancy S, the plain incoming mask A, and the
following subword of hits on the same tick clock,
separately. Suppress a hit when the right collision
just ended. Write
\[
             X(t)=A(t)\,[C(t)\lor\neg C(t-1)] .
\]
Equivalently each run of length at least two loses
its last hit, while a singleton hit survives exactly
when its Q is zero. The same polynomial equivalence
with F holds. Instead of S one may use the separate
m and a lists or the separate m and e lists.

To prove this, the [outgoing group rule](rank-mask-marks.md#a-projection-for-the-right-mark-alone)
supplies a third binary word using the next site's
plain mask alone,
\[
               Y(t)=C(t-1)(1-C(t))(1-C(t+1)).
\]
These are precisely the drops carrying Q. In particular
\(A=X+Y\) pointwise. One can verify the identity
directly. If \(A(t)=1,C(t-1)=1,C(t)=0\), the right
neighbor is empty at the hit, so the center drops and
\(C(t+1)=0\). Conversely a hit of C followed by two
zeros ends a group of outgoing runs, one tick before
the corresponding Q drop.

By [addition](additive-history.md) the separate A, X
and Y grammars give their joint word. Thus one recovers
the Q-labelled mask, moving the bit from the last hit
to the first by reversal and a bounded scan. Apply the
same two-length theorem as above. Conversely the
Q-labelled mask gives X by shortening the indicated
runs. Exterior C is taken as zero.

The [open-strip obstruction](rank-hit-counts-strip.md)
shows why retaining **some** information about the
alignment of the two edges matters. On that strip X
distinguishes all three center pieces. The middle hit
survives at either of two locations in the silent
cases and disappears in the visible case. Thus X
alone has exponentially large factor ratio there,
while the separate A and S ratios stay bounded.

## Checks

The [checker](rank-hit-counts.py) builds the two
count lists directly from A and C. It reconstructs
\(R,a,b,Q\) from S and these lists and checks them
against the inverse columns and the reflected
identities at widths 2 through 36. It also checks
the independent right-hand scan for Y and the
binary addition identity. At width 35 the
875,746 intervals give 358,478 zeros, 55,157 ones
and 462,111 larger y values. At width 36 there
are no y values equal to one, as expected from the
[even-width rule](rank-single-even.md#what-c-alone-gives).

    python3 rank-hit-counts.py
