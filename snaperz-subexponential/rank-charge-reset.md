# A birth can reset the seven-cut prediction

Use seven consecutive receiving sites \(l,\ldots,r=l+6\) in
inverse time and put \(j=l+3\). Follow the notation and
[local rules](rank-clock-charges.md#local-rules) of the
seven-site theorem. Write \(y_i\) for the remaining number
of left collisions in the present episode, zero on empty
ticks. The adjusted masses and their differences are
\[
        m_i=P_i+y_i,\qquad c_i=m_{i+1}-m_i,\qquad
        m_i'=m_i+u_i .
\]
Here \(P_i\) is the physical mass before site i and \(u_i\)
is the signed charge on the transition, equal to remaining
collisions minus received pile at a birth, zero otherwise.

Compare two intervals of rows \([v,B]\) with the same six
initial differences \(c_i\) and the same seven charge words.
The **initial counts can be different**. A common absolute
level of the masses is unnecessary for comparing counts.

**Reset theorem.** Each of the following suffices for identical
\(y_r\) on the *whole* interval.

* Site \(j+1=r-2\) is born on transition v in both copies.
* Site \(j=r-3\) is born on transition v in both copies, and
  in each copy it either receives more than one or faces
  a positive right neighbor at birth. Require \(B\ge v+2\)
  in this case.

Consequently any **nonzero charge** in one of these two places
is sufficient, with the indicated observation length. A unit
pile born facing an empty right neighbor cannot be charged.
It stays at one facing that empty neighbor until the first
left hit drops it. With \(m_r(v)\) also given, the theorem
determines the prefix mass \(P_r\), and hence its fluxes
and collision bits, from the charge records.

## Two useful consequences of the earlier proof

At a fixed \(y_i\) the update of \(y_{i+1}\) is injective.
For \(y_i=0\) the count is fixed. Otherwise, before adding
\(u_{i+1}\), this is subtraction of one modulo
\(c_i+y_i=x_i+y_{i+1}>0\). The old count lies in the range
from zero through \(c_i+y_i-1\).

We use the following two observations from the
[two-row argument](rank-clock-charges.md#two-rows-of-agreement).

1. Agreement throughout \([j,r]\) on **two consecutive rows**
   suffices for agreement at r thereafter. Indeed, truncate at
   any later disagreement at r. The proof uses the last such
   pair \(T_j\) on this suffix. Times \(T_{j+1},\ldots,T_r\)
   exist and increase strictly, giving \(T_j+4\le B\).
   The only earlier suffix time used in the proof is for the
   exclusion (3) at \(i=j-1\). There its conclusion of two
   agreeing rows from \(j-1\) also contradicts \(T_j\), since
   the exclusion is used at or after \(T_j\). The proof of
   unequal births used in that exclusion gives two such rows
   as well, or agreement at the output to the end. Nothing
   requires earlier common counts to the left of j.
2. If at some row the copies agree from \(j+2\) onward,
   \(c_j\in\{0,1\},\ c_{j+1}=0,\ y_{j+2}=0\), then the
   output agrees thereafter. The no-birth argument in (3)
   keeps the output equal until a first charge at j or
   \(j+1\). There the proof supplies two agreeing rows
   from j or agreement of the output to the end. Apply
   observation 1.

## The birth at the middle site

At v both copies have \(y_j=0,\ y_{j+1}=c_j\).
This latter count stays fixed in the transition. If positive,
it takes a collision on row \(v+1\), so the count at \(j+2\)
there must be \(c_j(v)-1\). A positive count at \(j+2\)
then gives the next count to its right by the same subtraction,
and a zero gives \(y_r=c_{j+2}\). Thus the counts from
\(j+1\) onward agree at \(v+1\), and by injectivity at v too.

If instead \(y_{j+1}=0\), then \(y_{j+2}\) agrees on v and
\(v+1\), and \(j+1\) receives a positive pile from j on
transition \(v+1\) by hypothesis. Thus on \(v+2\) the still
common count at \(j+2\) again fixes \(y_r\), either by a
collision or by being zero. Invert the last two updates of
\(y_r\) to get agreement on v and \(v+1\).

Equal new counts at j give observation 1. Unequal positive
births at j give agreement from j on \(v+2,v+3\), or
agreement of the output through the end, by the
[unequal birth comparison](rank-clock-charges.md#two-rows-of-agreement).
That comparison only needs initial agreement on the suffix
from j.

## A birth one site farther right

Put \(i=j+1\). At v we have \(y_i=0\), so \(y_{i+1}=c_i\).
This fixes \(y_r\) there and on \(v+1\). Indeed, if the
count at \(i+1\) is positive it collides at \(v+1\), giving
\(y_r(v+1)=y_{i+1}(v)-1\), and we invert to get \(y_r(v)\).
Otherwise use the zero at \(i+1\).

If \(B=v+1\) this finishes the comparison. Otherwise we
can use the row at \(v+2\).

**Equal births.** The two donor counts \(y_j(v)\) agree,
since the transfer is \(c_j+y_j-1\). If the donors both
drop or both stay occupied, observation 1 applies.
Otherwise their counts were one. The surviving donor had
its left neighbor absent, giving \(c_{j-1}=1\), still
true on \(v+1\) since the other donor had its left
neighbor present. The absent donor thus returns on \(v+2\).

Let q be the common newborn count at i. One copy starts
its collisions at \(v+1\), the other at \(v+2\). Thus
\(y_{i+1}\) on the waiting side must be \(q-1\) on
both rows, forcing \(q=1\). On
\(v+2\) both counts at \(i+1\) are zero, with the output
still agreeing. One i is empty so \(c_i=0\). Also
\(c_j=1\) from the empty donor at \(v+1\), with no
change on that step since one j and both i's were
occupied. Apply observation 2.

**Unequal births.** We show the same conclusion for any
common positive transfers, even when both are uncharged.
On the larger side the donor stays occupied and on the
smaller it drops. The donor count before transfer on the
smaller side is one. If the transfers differ by d the
other count is \(d+1\), giving \(c_{j-1}=d+1\). The
empty donor returns at \(v+2\). As in the unequal birth
comparison, the new counts at i merge at \(v+2\) since
both then collide and their right counts agree. Hence
\(d=1\). Write \(b+1,b\) for these counts on \(v+1\).
Every step below is needed only if observed. The output
agrees up to each new comparison by the update rule.

We claim that **both donor counts on \(v+2\) are two**.
The larger side has count two at j on \(v+1\), facing
\(b+1>1\) on its right. Thus its left neighbor is absent
and it stays at two. Since the empty \(j-1\)
failed to refill, \(c_{j-2}\le0\) at v. Otherwise it would
have received a positive transfer.

On the smaller side \(j-1\) is positive at v and
\(v+1\). Since \(c_{j-2}\le0\) at v, its left neighbor
must be positive at v and stays positive. Thus neither
mass in \(c_{j-2}\) changes on this step. On \(v+1\)
this smaller-side \(j-1\) drops into empty j, sending
\(c_{j-1}=2\). The birth is uncharged since the other
j is occupied, proving the claim.

The suffix from j now agrees for one row. If it agrees
again on \(v+3\), observation 1 applies. Otherwise only
one donor takes a collision at \(v+2\), which forces
\(b=y_i(v+2)=1\) since its count is two. On \(v+3\)
the counts at j are one and two, i is empty on both
sides, and the rest of the suffix still agrees.
We have \(c_j=1\) at \(v+1\) by the empty donor and
\(b=1\), with no change through \(v+3\) because at
least one j and both i's were occupied on each step.
So the two j's again send positive unequal amounts.
This returns to exactly the same comparison three ticks
later. Iterating gives agreement of the output through
the end, as claimed.

## Checks and the extra transition

The [checks](test_rank_charge_reset.py) pool all Catalan cycles
at widths 8 through 10 and the packed laps at widths 12, 16, 21,
22, 27 and 28, allowing comparisons between different widths
and different strip positions. Both kinds of reset occur with
different initial counts and with unequal newborn counts.
As in the seven-site test, refining groups of positions until
repetition checks all possible continued interval lengths.

At width 16 use sites 3 through 9 and compare inverse times
21 and 151. At both the mass list is
\((4,10,6,8,8,10,14)\) and the first charge vector has only
a two at the middle site. But \(y_9\) is one and three
respectively. The next charge at site 9 is \(-4\) and zero
respectively. Thus for the middle trigger the second transition
cannot simply be omitted.
