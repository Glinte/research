# A different clock at each sampled cut

A site with an exponential number of patterns forces high
mass scores for almost every short interval crossing that
site, **simultaneously for all sufficiently short delays**.
This removes even the last two exceptions to the
[three-delay obstruction](rank-block-grid.md) on most
intervals. The proof uses the [four crossing
intervals](rank-block-shifts.md) with a spatial change of
time on their endpoints.

Use inverse time t on a packed lap of width n. Extend the
prefix masses by \(P_{j+n}=n+P_j\) across the spatial
seam, and use periodic time indexing. Score g counts
different k-factors divided by k, maximized over positive
k using one lap and no wrap.

Choose two cuts on each side of a site within one proper
cyclic interval of width w.
At each sampled cut j choose a clock offset \(\lambda_j\).
Suppose for every two selected cuts i and j
\[
                |\lambda_i-\lambda_j|<|i-j| .
\]
This need hold only at the four sampled cuts, using their
positions in the chosen interval. Subtract their minimum
offset to arrange \(0\le \lambda_j\le H<w\).
For each of the four crossing pairs \(i<j\) use the
individual score of
\[
                   P_j(t+\lambda_j-\lambda_i)-P_i(t).
\]
Call the maximum Q.

**Theorem.** The chosen site's occupancy score is at most
\[
                \binom{n+w+2H}{w+2H}\operatorname{poly}(n,Q).
                                                               \tag{1}
\]
As before, spatial wrap does not change the zero flux at
the physical seam. No native sector hypothesis is needed.

## Almost all intervals, uniformly over lags

Suppose a site has score at least \(2^{\epsilon n}\) for
fixed \(\epsilon>0\). There are positive constants
\(\delta,\eta\) such that at large n the following holds.
Choose growing \(s\le\delta n\), and any integer \(H\ge0\).
Take the s consecutive cuts immediately to the left and
the s consecutive cuts immediately to the right of that
site. Among all \(s^2\) crossing intervals \([l,r)\)
at most
\[
                    O((H+1)s^{3/2})                         \tag{2}
\]
have **even one** delay \(|h|\le H\) for which the score of
\(P_r(t+h)-P_l(t)\) is at most \(2^{\eta n}\). In particular
the fraction tends to zero for \(H=o(\sqrt s)\).

Indeed discard the nearest H cuts on each side at
cost \(O(Hs)\) intervals. For each fixed h give the left
cuts offset zero and the right cuts offset h, then
normalize by the minimum. The strict slope inequality
holds. Draw an edge for a crossing score at most
\(2^{\eta n}\). No two left cuts share two right neighbors,
by (1) with \(\delta,\eta\) small enough. If \(H\ge s\)
there is nothing to show. The
[degree bound](rank-block-shifts.md#four-crossing-intervals-already-suffice)
gives \(O(s^{3/2})\) edges per h. Sum over h for (2).

The bound (1) also works directly for any one set of
compatible prescribed offsets, even of order s.
Consequently subexponential counting follows if for every
site a growing \(s=o(n)\) gives a positive fraction of
crossing intervals with subexponential scores, where each
interval can use its own best delay of size
\(o(\sqrt s)\). One can instead use a single prescribed
strict profile on the participating cuts of that
neighborhood. All asymptotic conditions are uniform.
The [site counter](local-history.md) needs none of these
choices as input. Growth of the scores is open.

## Recovering a short block by causality

Write \(W_{ij}(t)=P_j(t+\lambda_j)-P_i(t+\lambda_i)\).
Each W is a cyclic shift of its measured word so has
score at most \(Q+1\).

Write the selected cuts as \(l_1<l_2<r_1<r_2\).
With subscripts on W now picking these cuts, set
\[
          A=W_{11},\quad B=W_{22},\quad
          C=W_{12},\quad D=W_{21}.
\]
We show that any pair of these readings except C,D
determines the target history given a short initial row.

Take the union of the two measured intervals. It
contains the site. For each of its two exterior cuts e
we need to know a reading between e and an interior
cut m. For two intervals sharing an endpoint take the
given readings and their difference, supplying the
two adjacent subinterval totals. Here m is their
shared interior cut. For A and B use the readings
directly. The left exterior \(l_1\) then uses
\(m=r_1\) and the right exterior \(r_2\) uses
\(m=l_2\).

For times \(0,\ldots,k-1\) supply both readings from
\(-H\) through \(k-1+H\), with the time origin at
any tick. Also supply every prefix mass in the union
on ticks \(-H,\ldots,0\). This initial information
costs at most \((n+1)\binom{n+w+2H}{w+2H}\) possibilities.
Start at tick \(-H\) with one prefix mass and the piles
from \(l_1-H\) to \(r_2+H-1\). Take each physical pile
just once if needed twice. The radius-one update gives
the required data on the shrinking interval. At any
copy of the seam use the known constant prefix mass.

To recover an interior mass at time t trace the
[local inverse rule](local-history.md#1-enough-local-information)
back to tick zero or the **first** encountered exterior
cut. The recurrence uses only preceding masses at a
cut and its two neighbors, since the neighboring piles
are successive differences. If a trace starts at a
sampled interior cut j, any query at an exterior cut e
at positive time u satisfies
\[
          u-\lambda_e\le t-|j-e|-\lambda_e<t-\lambda_j.
\]
Thus such a trace strictly decreases the time measured
on the sampled clocks. An exterior query itself uses
\[
    P_e(u)=P_m(u+\lambda_m-\lambda_e)\ \pm\ W(u-\lambda_e)
\]
with the appropriate reading and sign, plus on the right
and minus on the left. The interior mass on the right
has exactly the same clock time \(u-\lambda_e\) as the
exterior query. So there are no cycles, even if an
individual substitution increases the physical time.

Start by requesting the target's two bounding masses
at every tick from zero through \(k-1\). Before reaching
a sampled cut the recurrence only decreases physical
time. All subsequent clock times are at most \(k-1\).
Every positive-time query has clock time at least
\(-H\), and any substitution into nonpositive time
uses only the supplied initial data. This proves that
the margins suffice and establishes the recovery claim.

## Applying the four-word lemma with margins

Encode the simultaneous window of each word W at a
tick t by the integer
\[
          \sum_{j=-H}^H (8n+1)^{j+H} W(t+j).
\]
Our unwrapped block has width less than n, so each
letter has absolute value at most \(2n\). The encoding
is injective by successive reduction modulo \(8n+1\).
A k-factor of the encoded word gives the original
factor with exactly the required margins. At most
\((k+2H)(Q+2)\) original cyclic factors occur,
including for lengths exceeding p by counting starts.
The [phrase bound](local-history.md#4-bounding-the-number-of-phrases)
therefore gives individual polynomial-size grammars in
n and Q.

This encoding is linear, so \(A+B=C+D\) still holds.
By the recovery claim every required pair leaves at most
\((n+1)\binom{n+w+2H}{w+2H}\) possibilities for a
k-factor of the target site. The
[four-word lemma](rank-block-shifts.md#a-four-word-lemma-with-one-missing-pair)
proves (1). The [checks](test_rank_block_grid_shifts.py)
exercise all five reconstructions with different offsets
on packed laps, including intervals crossing the seam.
