# Replaying one interval from its mass and its reflection

Take a nonempty interval of sites \([l,r)\) of length b, without
spatial wrap, on the inverse packed lap of width n. Number the
packed start zero and extend periodically. At time t let
\(P_i(t)\) count the particles strictly before site i and put
\(S(t)=P_r(t)-P_l(t)\). Consider two scores on times 0 through
\(p-1\), excluding the return.

* G is the factor ratio of the **joint** record
  \((S(t),S(-t))\).
* D is the factor ratio of the list of all b piles read as
  **one letter** per tick.

The factor ratio is the maximum of one and the number of
distinct k-letter factors divided by k over positive k, with
no wrap. For \(B=\min(n,b(b+1)/2)\) we have
\[
  G\le 4(n+1)^2(D+1),\qquad
  D\le (n+1)^2\binom{n+b}{b}\binom{n+B}{B}^{\!2}(G+1).       \tag{1}
\]
This holds at odd and even widths. In particular for
\(b=o(\sqrt n)\) subexponential growth of either score is
equivalent to subexponential growth of the other.

Consequently it suffices to cover all sites by intervals of
width \(o(\sqrt n)\) with uniformly subexponential G. No
overlap or divisibility condition is required. The
[history counter](local-history.md) works from n alone since
each site's history is a projection of its block history.
This criterion concerns a single spatial interval at a time.
Related tests use [crossing intervals](rank-block-shifts.md)
or [different delays](rank-block-grid.md). Bounding G on the
actual packed laps remains open. Separate scores for the two
directions would give only the score of S up to a change of
origin. The proof uses their alignment.

## Columns between two clocks

At cut i use the [monotone clock](crossing-duality.md)
\[
       z_i(t)=t+n-P_i(t),\qquad
       T_i(a)=\min\{t\in\mathbb Z:z_i(t)\ge a\}.
\]
It has increment \(1+F_i(t)\) with
\(F_i=x_{i-1}[x_i=0]-[x_{i-1}>0]\) at internal cuts
and zero flux at cuts 0 and n. In particular
\(a-n\le T_i(a)\le a\).

At each t mark the integer columns
\[
                       z_r(t)<a\le z_l(t).
\]
There are S(t) of them. A column a is marked precisely
at the ticks from \(T_l(a)\) through \(T_r(a)-1\). Its
length is
\[
                         T_r(a)-T_l(a)=S(1-a).               \tag{2}
\]
Indeed \(z_i(t)<a\) is equivalent to \(P_i(t)\ge h\)
with \(h=t+n-a+1\). For \(1\le h\le n\), the
[packed retiming identity](rank-clock-waves.md#one-comparison)
makes this equivalent to \(P_i(1-a)\ge h\). Outside that
range the two tests are automatically equal. Counting ranks
in the block proves (2).

The same identity proves the first inequality of (1). For
a k-letter factor starting at t it suffices to know both
prefix masses on the ticks \(t-n,\ldots,t+k-1\).
The block history there determines the right neighbor's
support up to at most [four choices](local-history.md#1-enough-local-information),
using the last pile. Thus one initial \(P_r\) gives the rest
by its flux, and \(P_l=P_r-S\). There are at most
\((k+n)(D+1)\) cyclic block factors of that length, also
when longer than p by counting starts.

## Reconstructing the block

For a desired start t take all times and clock values relative
to t. Supply the initial block row, \(z_r(t)-t\), and the list
of departure times \(T_r(a)-t\) for the initially marked
columns in increasing order of a. Each entry is between one
and n. The other input is the length-\((k+n)\) cyclic factor
of the joint mass record starting at t.

At current time u write \(R=z_r(u), L=z_l(u)\). Keep the
departure times of all currently marked columns.

1. If \(S(u)>0\), \(z_r(u+1)\) cannot exceed L. Indeed its
   increment is one for an empty last pile and either zero
   or the pile size for a positive last pile. Thus its
   increment is exactly the number of departures at \(u+1\).
   If \(S(u)=0\), the last pile is empty and the increment
   is one, even though no column was marked.
2. Now \(z_l(u+1)=z_r(u+1)+S(u+1)\). Both exterior fluxes
   are the corresponding increments minus one. Advance
   the block by the [inverse rule](local-history.md#1-enough-local-information)
   using these fluxes and its current piles.
3. Drop the departing columns. For each newly marked a
   we have \(T_l(a)=u+1\), so use \(u+1+S(1-a)\) as its
   departure time. The reflected input supplies this length
   at index \(a-1\), in absolute time. Only indices from t
   through \(t+k-1+n\) can be needed, because \(u\le z_r(u)\)
   and \(z_l(u+1)\le u+1+n\).

This proves replay by induction. It remains to count the
possible starting lists of departures.

## Why the list has few runs

The initial marked columns split into intervals
\((z_{i+1}(t),z_i(t)]\) of sizes \(x_i(t)\) for
\(l\le i<r\). Within the interval for i, **all but the
first \(r-1-i\) columns have the same departure time**.

For a nonempty interval start with the first future
increment of \(z_{i+1}\), from tick v to \(v+1\).
It exists by \(z_{i+1}(u)\ge u\). Until then the pile at
i stays positive, since \(z_i\) is nondecreasing and
\(z_{i+1}\) is fixed. The increment occurs when its right
neighbor is empty, with the exterior treated as empty.
Then
\[
                    z_{i+1}(v+1)=z_i(v)\ge z_i(t).
\]
At the terminal site this uses the bound of one on its pile.
Thus all these columns cross cut \(i+1\) at the same tick.
For \(i+1=r\) we are done. Otherwise site \(i+1\) is empty
at v, so
\[
           z_{i+2}(v+1)=z_{i+1}(v)+1=z_{i+1}(t)+1.
\]
At \(v+1\) all but the first column are therefore in the
interval for site \(i+1\), starting at its first column.
Repeat there. At most one column is lost per site before
the final crossing. This proves the assertion.

Hence there are at most \(\sum_{i=l}^{r-1}(r-i)=b(b+1)/2\)
runs, and at most n columns. Departure times are nondecreasing.
Specify B run lengths, padded with trailing zeros, of sum at
most n. Also specify B nondecreasing departure times in
\([0,n]\), padding at the end with n. Each list has at most
\(\binom{n+B}{B}\) possibilities. The initial row and clock
cost at most \(\binom{n+b}b(n+1)\) choices. Multiplying by
\((k+n)(G+1)\) cyclic factors and dividing by k proves (1).

The [checks](test_rank_block_reflection.py) replay every
interval at every starting tick through width 15, including
starts with no marked columns and factors crossing the packed
return. They check the common departure time within each
initial pile, and compare the column lengths with the
reflected piles separately at widths 6, 12, 19 and 21.
