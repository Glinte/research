# A finite spatial scale for the native excess test

Under the [stationary assumptions](rank-native-excess.md) let
h be the entropy rate in bits of one unmarked collision bit.
Among w consecutive cuts, let \(p_w\) be the probability
that **some** interval between these cuts carries at least
five more particles than sites on **some** row from 0 to 27.

For every positive integer L,
\[
           h\ \le\ p_{2^{L+18}}+\frac{16}{L}.             \tag{1}
\]
Thus the [packed short-window obstruction](rank-spread-code.md#a-stationary-limit-of-packed-windows)
at even widths, with limiting entropy at least \(a>0\),
forces a finite local witness. Take
\(w=2^{18+\lceil32/a\rceil}\). On the sampled subsequence,
the lower limiting probability of the interval excess
on **row zero alone** within w cuts is at least \(a/56\).
Indeed \(p_w\ge a/2\), the 28 rows have the same marginal
law and the event is on finitely many coordinates.
Spatial or temporal boundary effects vanish at this fixed w.
The constants are large. The point of the estimate is
a scale depending only on the entropy lower bound.

## A dictionary from one rectangle

Give the initial cut index a uniform random position among
the w cuts, independent of the history. Read its K collision
bits from tick 27, where \(K\ge64\) and \(T=K+27\).
The entropy is at least Kh by stationarity. Analyze
a rectangle where the excess condition does **not** occur.
For heights on the cuts we then have
\[
             H_j(t)-H_i(t)\le4
               \quad (i\le j,\ 0\le t\le27).               \tag{2}
\]
Choose one common additive origin and number the cuts
from 0 to \(w-1\).

We first give two spatial intervals on which nearly every
reading can be encoded in 60 bits.

* An interval with height range at most four over all
  28 rows has at most \(25T\) exceptional cuts. In the
  [height certificate](rank-native-height.md#tracking-the-finite-ends),
  use terminal budget \(2T\) instead of 128. At distance
  at least T from the ends, the entire reading agrees
  with a trajectory of period dividing 60 after tick three.
  Every charge in the recursion increases by a factor at
  most \(T/64\), so the total is at most
  \(1576T/64\le25T\).
* An interval constant in height on any one of the first
  28 rows has at most \(2T\) exceptions. Its interior
  agrees with the all-one configuration for the required
  duration by radius-one locality.

On either kind of interval use the first 60 bits and repeat
them, with a separate code for exceptions.

Call j a record when \(H_j(0)\) is strictly lower than
at all preceding cuts from 0. Take the records at \(j\ge T\).
Each such height remains at its initial value through time T.
Indeed
\[
           H_i(t+1)\ge\min(H_{i-1}(t),H_i(t)).
\]
The left neighbor stays above the record through time
\(T-1\), forcing a unit descent to the record and hence
no change. This is the [temporary separator](critical-records.md#1-a-finite-record-keeps-a-cell-empty)
argument.

For two successive retained records \(a<b\), call
\([a,b)\) a complete block of length \(d=b-a\).
Until the next record, or the end of the rectangle,
the initial heights are at least the record value.
They remain at least that value through time 27 by the
same minimum inequality. They stay at most four higher
by (2). Thus every complete block and the final record
suffix satisfy the first interval test above.

There is a second code for a complete block. The initial
occupancies from site a through \(b-1\) sum to \(d-1\),
since the record falls by one. The two boundary currents
are zero through tick \(T-1\), so these occupancies suffice
for the whole block evolution. At cut a a stationary height
means a zero collision bit. All other collisions in the
block use two internal sites. Given d and the position
in the block, choose among
\(\binom{2d-2}{d-1}\le4^d\) occupancy words and use
\(2d\) bits.

## The prefix before the first retained record

There may be a long prefix with no retained record,
including the case of no retained record at all.
We show that its cost in exceptional cuts, including
the final record suffix for convenience, is at most
\(2200T\). The complete blocks above are counted separately.

Discard the first \(T+27\) cuts of the prefix or the
entire prefix if shorter. Write m for the minimum of
row zero over the first T cuts in the nonempty case.
On the prefix from cut T onwards initial heights are
at least m and at most \(m+4\), by the absence of records
and (2). After the trim, through row 27 the heights are
in \([m,m+31]\) by minimum propagation and the unit
upper bound on a one-step increase.

Process the remaining interval by raising a lower bound
\(\ell\), initially m. If no height exceeds \(\ell+4\),
use the first interval test and finish. Otherwise take
the rightmost cut k with such an excess at some time v
from 0 through 27. The portion strictly to its right
passes the first interval test. On the portion through k
all heights at v are strictly above \(\ell\) by (2).
Remove at most 27 cuts on the left so this strict inequality
holds through row 27 by minimum propagation.

Now descend from time \(v-1\) to zero. At each step t
the remaining interval at \(t+1\) is strictly above
\(\ell\). Its heights at t are at least \(\ell\).
Those equal to \(\ell\) form a possibly empty **initial
constant interval**. Otherwise a step down to \(\ell\)
would force the same height at the next time. Remove this
constant interval using the second test. Continuing this
way leaves an interval on which the lower bound can be
raised to \(\ell+1\) on all 28 rows.

There are at most 27 raises, since \(m+31\) was the upper
bound. Counting the final record suffix too, this gives
at most 29 applications of the first test, 729 applications
of the second and 729 further trimmed cuts. The total is
\[
     T+27+729+29(25T)+729(2T)\le2200T.
\]

## Averaging the block scales

Use a two-bit tag for literal, periodic or complete-block
coding. Allow 60 further bits and two fields of
\(\lceil\log_2(K+1)\rceil\) bits for length and position.
If (2) fails just send the literal K bits. Otherwise use
the complete-block code for \(d\le K\) and the periodic
or literal code elsewhere. The receiver can decode a
prefix-free description with these fixed header fields.
For a complete block of length \(d>K\), the fraction of
exceptions is at most \(\min(1,25T/d)\le\min(1,36K/d)\).
Hence the expected length bound gives
\[
 h\le p_w+\frac{62+2\lceil\log_2(K+1)\rceil}{K}
       +\frac{2200(K+27)}w+
       \mathbb{E}\sum_B\frac{d_B}w q_K(d_B),              \tag{3}
\]
where the sum uses complete blocks B on good rectangles
and
\[
 q_K(d)=
 \begin{cases}
     2d/K & d\le K,\\
     \min(1,36K/d)&d>K.
 \end{cases}
\]

The **retention cutoff depends on K**. To sum (3) use
all consecutive record pairs in the same initial w-cut
interval. A complete block for any K is one of these
pairs, and the extra pairs can only increase the bound.
They are disjoint and their total length is at most w.

Sum over \(K=2^m\) for \(m=6,\ldots,L+5\).
For each d the sum of \(q_K(d)\) is at most 12.
The tail \(K\ge d\) costs at most four, the at most six
scales \(d/64\le K<d\) cost at most six, and the smaller
scales cost less than two by geometric summation. The
header terms sum to less than three since
\(\sum_{m\ge6}(64+2m)2^{-m}<3\). Finally
\(\sum(K+27)\le91\cdot 2^L\), so the spatial trim term
sums to less than one for \(w=2^{L+18}\). Dividing by L
proves (1).

The [finite checks](test_rank_native_excess.py) compare the
prefix partitions and the record-block collision decoder
with literal ring evolutions. They also check the dyadic
charge at small lengths and near powers of two.

    python3 -m unittest test_rank_native_excess test_rank_native_height
