# Two adjacent blocks read in opposite directions

Work on the inverse packed lap of width n from the root, with
periodic time indices. Let \(P_i(t)\) count the particles strictly
before site i. Choose cuts \(0\le l<m<r\le n\). Write
\[
 A=P_m-P_l,\qquad U=P_r-P_m,\qquad B(t)=A(-t),\quad V(t)=U(-t).
\]
Call a pair crossing if it takes one reading from each block.
For any of the four crossing pairs we can recover the same
histories up to a bounded choice of starting data.

For a word X put \(d_X(k)\) equal to the number of different
cyclic factors of length k, \(e(X)=\max_{k\ge1}d_X(k)/k\).
This differs from the usual score without wrap by at most one.
Set
\[
 W=(A,B,U,V,P_l,P_m,P_r,x_{[l,r)}),\qquad
 H=d_{P_m}(n+1),\qquad C=\binom{n+r-l}{r-l}.
\]

**Theorem.** For any crossing pair Z,
\[
                 d_W(k)\le C H\, d_Z(k+2n).
\]
Consequently \(e(W)\le(2n+1)C H e(Z)\). For adjacent blocks
of a partition with sublinear maximum width and subexponentially
many short mass words as in the
[neighboring block bound](rank-block-anchor.md), all four
crossing scores are subexponential if any one is.
No claim on their actual growth is needed for the comparison.

## Recovering the right flux

Take first \(Z=(A,V)\). For a requested start s give the
following data.

* The initial piles on \([l,r)\) at s, with at most C choices.
* The prefix \(P_m\) from \(s-n\) through s, with H choices.
* The pair Z from s through \(s+k+n-1\).

Write \(z_i(t)=t+n-P_i(t)\), using clock values relative
to s if the absolute start is unknown. The initial piles give
both other clock values at s. For the right block mark the
columns \(z_r(t)<a\le z_m(t)\). By the
[column identity](rank-block-reflection.md#columns-between-two-clocks),
column a enters at \(T_m(a)=\min\{u:z_m(u)\ge a\}\) and
leaves at
\[
                            T_m(a)+V(a-1).
\]
Whenever we need this time, the entry is already known.
Indeed \(z_m(s-n)\le s\le t\le z_r(t)<a\), so the supplied
past and the computed middle clock through t suffice. The
index \(a-1\) is between s and \(t+n-1\).

For each tick t with the current piles known, the middle flux
\(F_m\) comes from an internal pair of piles. The **ordinary**
reading gives
\[
                     F_l=F_m+A(t+1)-A(t).
\]
The **reflected** reading gives \(F_r\) as follows. In a
nonempty right block the increment \(1+F_r\) cannot exceed
its mass. It is the number of the current columns leaving
at \(t+1\). In an empty right block this increment is one.
These are exactly the two cases of the
[clock replay](rank-block-reflection.md#reconstructing-the-block).
Now advance every pile by the [inverse rule](local-history.md#1-enough-local-information)
and every boundary clock by one plus its flux. Induction
recovers the ordinary strip and all three prefix words for k
ticks. This works even if the right block never empties.

For \(Z=(A,U)\) replace the column calculation by
\(F_r=F_m+U(t)-U(t+1)\), as in the
[ordinary split](rank-block-mass.md#three-scalar-observations).

## Finishing both time directions

For either pair use the reconstruction starting n ticks before
the desired start and run it for \(k+n\) ticks. It uses just
\(k+2n\) letters of Z. On every cut i of the strip we know
the ordinary prefix there by adding or subtracting piles
from the middle prefix. The identity
\[
                 [P_i(-t)\ge h]=[P_i(t-n+h)\ge h],
                 \qquad 1\le h\le n,
\]
now gives all reflected prefixes on the target, hence
also the reflected piles by differencing. Thus the same
bound holds if W includes its entire reflection. Reversing
time swaps A with B and U with V and preserves the number
of cyclic factors, giving the other two cases.

The [tests](test_rank_block_mixed.py) check every split at
every starting tick through width 12 and selected splits
through width 22 for longer than a full lap.

    python3 -m unittest test_rank_block_mixed
