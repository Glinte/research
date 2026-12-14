# Counting from a chain of ordinary block totals

Take the packed lap of width n starting at the root, in inverse
time. For a history W let \(e(W)\) be the largest number of
distinct cyclic length-k factors divided by k over positive k.
The nonwrapping score g satisfies \(g\le e\le g+1\).
Write \(P_j\) for the total strictly before site j.

**Partition criterion.** Partition the row into consecutive
nonempty blocks of maximum width \(b=o(n)\). For each block I
score its ordinary particle total \(S_I\) separately. It suffices
for deterministic subexponential counting that
\[
           \sum_I \log\big((n+1)e(S_I)\big)=o(n).              \tag{1}
\]
There is no joint reading in (1). The number of blocks may
grow. For example, with \(\lceil\sqrt n\rceil\) roughly equal
blocks it suffices to bound the maximum score by
\(\exp(o(\sqrt n))\). The counter takes n alone and never has
to generate the partition or measure any score.

Another formulation uses arbitrarily fine **fixed** partitions.
For each fixed positive integer m divide the sites into m nearly
equal blocks. Suppose for each fixed m the m ordinary totals
have subexponential scores as n grows. This also suffices,
even with no growth estimate uniform in m. In fact one can
use any unbounded sequence of fixed m, and the endpoints may
vary as long as the maximum block width is \(O(n/m)\) with an
absolute constant.

The [previous partition criterion](rank-block-anchor.md)
needed just the maximum over blocks, but scored the total
**together with its reflection**. Here we pay for propagating
the bound between blocks. Neither growth estimate is proved for
the packed laps. The [open strip](rank-block-strip.md)
illustrates why a single ordinary total needs extra information
at a boundary.

## Propagating a bound

The [first disagreement theorem](rank-block-breaks.md)
gives an absolute C with
\[
       e(P_l,P_r)\le C(n+1)^2 e(P_i)\,e(P_r-P_l)^3,
                   \qquad i\in\{l,r\}.                       \tag{2}
\]
The right side uses separate scores. The result is linear
in the score being carried forward. The basic reason is that
when two histories first disagree, two of the three records
(the known endpoint, the total, its reflection) must branch
within n ticks of each other. Counting only prefixes with
more than one continuation avoids a product of two unrestricted
factor counts.

Start with \(P_0=0\) of score one. Apply (2) to successive
blocks and project each joint record to the next endpoint.
For **each** block this gives
\[
              e(P_l,P_r)\le
              \prod_I C(n+1)^2 e(S_I)^3.
\]
Only now pay for the starting piles. Any joint boundary
factor and the first row in a block determine the subsequent
piles there by the [inverse rule](local-history.md#1-enough-local-information),
because differences of consecutive boundary values give
both exterior fluxes. There are at most \(\binom{n+b}b\)
initial lists for each block. This cost occurs **once** in
the bound on an individual site, regardless of how many
blocks separate it from the head.

Consequently the logarithm of the bit work of the
[site counter](local_history.py) is at most
\[
        O\left(\log(n+1)+\log\binom{n+b}b+
                \sum_I\log\big((n+1)e(S_I)\big)\right).       \tag{3}
\]
This proves (1). For fixed m as above, divide (3) by n
and take the upper limit. The sum contributes zero and the
binomial contributes \(O(\log(2m)/m)\) with an absolute
constant. Send m to infinity. The same algorithm is used for
every m, so no effective choice of m as a function of n is
needed.

## Different paths for different sites

Put vertices at all cuts, numbered 0 through n. For \(l<r\)
give the undirected edge between l and r the cost
\[
                        \log((n+1)e(P_r-P_l)).
\]
Let \(D_j\) be the shortest path cost from either 0 or n to j.
The endpoints both have constant histories. Iterating (2) gives
\(\log e(P_j)=O(D_j)\). Edges on a path may overlap or go
backwards, and their spatial lengths have no cost in this step.

For each site a choose an interval \(l\le a<r\). It suffices
that the following expression be \(o(n)\), uniformly over sites,
for some choices of these intervals.
\[
 \log\binom{n+r-l}{r-l}+\min(D_l,D_r)+\log((n+1)e(P_r-P_l)).
                                                               \tag{4}
\]
Indeed use (2) once more for the chosen interval and replay
its piles. The last interval is the only one that has to
be short. In (4) it is enough to have a path to **one** of
its endpoints. This permits, for instance, a different
sequence of long intervals for each site.

## A delay at each edge

One can also use an ordinary score with a time delay.
Choose an ordered pair of distinct cuts i,j and a nonnegative
integer d. Let
\[
                   S(t)=P_j(t-d)-P_i(t).
\]
Use any d when \(i<j\). When \(i>j\) use \(2d>n\).
An edge with cost \(\log((n+2d+1)e(S))\) can be used
in **either** direction on the paths. It can also replace
the final edge term in (4), with the same spatial interval
between its endpoints. In particular every block of (1)
can have its own nonnegative d if its right cut is read
d ticks earlier in inverse time and \(n+1\) is replaced by
\(n+2d+1\) in the cost. There is only one delay per edge.

To verify this, use effective width \(N=n+2d\) and two words
\[
                X(t)=P_i(t),\qquad Y(t)=P_j(t-d)+2d .
\]
They lie in \([0,N]\), and both clocks \(t+N-X(t)\) and
\(t+N-Y(t)\) are nondecreasing. At \(d=0\) the ordinary
theorem applies. For \(d>0\) one has \(Y(t+1)\ge X(t)+1\).
Indeed if \(i<j\) then
\(P_i(t)\le P_j(t)\le P_j(t+1-d)+d-1\).
Otherwise use \(2d>n\). Thus \(Y(t)>X(t)\) since Y
increases by at most one per tick. The second clock on the
next tick never exceeds the first clock on the current tick,
as required for replay.

For either \(Z=X,Y\) and every integer rank h,
\[
                 [Z(2d-t)\ge h]=[Z(t-N+h)\ge h].
\]
This follows from [threshold retiming](rank-clock-waves.md#one-comparison),
using threshold \(h-2d\) for the underlying \(P_j\) in the
case of Y. Equivalently translate both histories by d,
replacing \(Z(t)\) by \(Z(t+d)\), and the usual reflection
fixing zero holds with width N. These are all the hypotheses
of [the two-clock proof](rank-block-breaks.md).
The effective total \(Y-X=S+2d\) has score \(e(S)\).
We obtain
\[
        e(X,Y)\le C(N+1)^2 e(P_a)e(S)^3,\qquad a=i,j.
\]
A length-\((k+d)\) joint factor gives k aligned letters of
the original pair \(P_i,P_j\). Hence returning to common
time costs at most an extra factor \(1+d\), which is
absorbed by the absolute constant in the logarithmic bound.

The [replay checks](test_rank_block_paths.py) exercise every
ordered pair through width 12, including both orientations of
ordinary spatial intervals for the large delays, and selected
delays exceeding a lap through width 21.

    python3 -m unittest test_rank_block_paths
