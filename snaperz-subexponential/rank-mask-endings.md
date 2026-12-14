# Only the paths that end inside a strip

A path entering a strip can carry a complicated amount all the way
through it without ever affecting a collision there. For counting
the packed period we can drop that amount entirely. The remaining
record specifies just the **last site** of selected paths.

Use inverse time from the packed root, zero-based sites, and the
cyclic score E (maximum distinct k-factor count divided by k).
Write \(M_i=S_{i-1}S_i\) for the adjacent occupancy bit and
\(D=\max_h E(M_h,M_{h+1})\), with exterior masks zero.

Follow [pile paths](rank-mask-transport.md#following-a-pile).
A path stays when the next site is occupied. Otherwise it moves
one site right if its size exceeds one and ends if its size is
one. A unit left behind starts a different path. For integers
\(0\le b<w\), define a word \(Z_l=Z_l^{b,w}\) on ordinary ticks.
On a positive transfer across edge l let a and d count the
**other** transfers on the same path before and after this one,
respectively. Put
\[
                 Z_l(t)=d+1\quad\text{if } a\ge b,\ b\le d<w,
                                                               \tag{1}
\]
and zero at every other tick. The last occupied site is \(l+d\).
This only records paths that cross the band of radius b around
l and stop before \(l+w\). It uses neither the size of the
entering pile nor any waiting times. On the noncollision clock
the positive transfers on the path are exactly a maximal run
of positive [diagonal entries](rank-mask-diagonals.md#the-path-in-the-other-time-direction)
in the other direction. Thus (1) can also be measured by the
distances to the two ends of that run.

## Counting test

Assume
\[
                 \mathbb E_{i\ne j}\log_2 E(M_i,M_j)=o(n) .     \tag{2}
\]
All pair averages use distinct internal edges in order. Fix
\(\epsilon>0\). Suppose \(D\ge2^{\epsilon n}\) on a subsequence.
For every sufficiently small fixed \(\eta>0\), put
\(w=\lfloor\eta n\rfloor\). For **each fixed b**, at least
\[
                         c_\epsilon w^2/(b+1)                  \tag{3}
\]
ordered pairs \(l,i\) at distance at most w satisfy
\[
                        E(Z_l^{b,w},M_i)\ge 2^{\epsilon n/2}
                                                               \tag{4}
\]
at all sufficiently large widths in this subsequence.
The pairs can be chosen at distance at least \(w/32\).
The threshold for n can depend on b and \(\eta\).

Consequently, in addition to (2), it suffices to show for
arbitrarily small fixed \(\eta>0\) that
\[
      \inf_{b\ge0} (b+1)\limsup_n
        \frac1n\mathbb E_{l\ne i}\log_2 E(Z_l^{b,\lfloor\eta n\rfloor},M_i)
                       =0.                                    \tag{5}
\]
Indeed (3) and (4) would give a positive lower bound independent
of b for each such \(\eta\). The [two-mask algorithm](rank-local-pairs.md)
then takes subexponential work from n alone. One can use
[ordinary XORs](rank-mask-passages.md) in (2). The growth
conditions are open. Only one endpoint reading at a time
appears in (4), together with a **different** ordinary mask.

## Replay without the amounts

Choose \(l\ge b+4,\ l+b<r\le n,\ r-l\le w+1\).
Give the ordinary masks
\[
                    [l-b-3,l+b+1]\quad\text{and}\quad r,       \tag{6}
\]
as well as \(Z_l\). On a k-tick interval these data with
\(2n+3\) ticks of margin on either side allow at most
\[
                     2^{2b+2}\binom{n+r-l}{r-l}                \tag{7}
\]
different words of **all** the masks from l through r.
Supply the initial row on \([l,r)\) and the terminal support
bits for sites \([l-b-1,l+b]\) on the penultimate tick of the
enlarged interval. The [backward fill](rank-mask-fibers.md#which-paths-survive)
gives those supports throughout, except for the outermost ticks.

Track each positive pile in the strip by either its actual size
or a last site, truncating that site to \(r-1\). With a known
size, use the usual update. With a last site, stay on a right
collision. On a discharge move if still short of that site,
otherwise delete the label. The actual decision at \(r-1\)
does not matter since any move goes outside the strip. In both
representations the site left behind on a discharge gets
\(1-M_j\) at site j, starting a new unit path if positive.
A stay of an exactly tracked pile adds \(1-M_j\) to its size.
At the two boundaries the necessary collision bits \(M_l,M_r\)
are given.

A positive incoming transfer is visible when site l changes
from vacant to occupied. For this path we can choose a
representation as follows.

* Look back for b preceding transfers. If the path started
  earlier in space than this search covers, the search succeeds.
  If there were fewer than b transfers, we reach its birth as
  a unit. Replay its known stays and moves up through entry to
  obtain the exact size. A predecessor of a pile is read from
  the preceding supports. A previously vacant site means a move
  from the left, a previous right collision means a stay, and
  previous occupancy without a right collision means a new unit.
* Otherwise look ahead for b more transfers. A discharge without
  a move ends the path. If this happens before the b transfers,
  use that last site.
* In the remaining case read \(Z_l\). A positive code supplies
  the last site and a zero means \(d\ge w\), so use \(r-1\).

Both searches fit the stated supports and margins by the
\(2n-2\) lifetime bound. This proves (7). In particular varying
any number of amounts on paths crossing the strip does not
require one bit per crossing.

The [reference replay](rank_mask_endings.py) implements both
representations. Its [tests](test_rank_mask_endings.py) check
the diagonal distances through width 19 and reconstruct strips
across the seam through width 17. On width 21, replacing the
radius-one codes by all zeros can change the output.

## A conditional version of the neighborhood bound

Take the [finite graph of words](rank-mask-bidirectional.md#a-bound-using-neighborhoods-in-a-graph)
with cyclic joint score at most F on every graph edge, F at
least one. There are no isolated vertices. Attach an arbitrary
additional word \(U_v\) to each vertex v on the same clock,
with \(E(v,U_v)\le J\).

For every length K we can assign each start to a vertex v
so that among the starts assigned v the K-words of
\[
                        v,\quad N(v),\quad U_v
\]
together have at most \(KJ\operatorname{poly}(F)\) possibilities.
Here \(N(v)\) denotes the list of all neighbors and the polynomial
depends on the graph. The dependence on J is **linear**, regardless
of the graph size. There is no assumption involving \(U_v\) and
the neighbors.

Use the [cover, bins and reference fields](rank-charge-pairs.md#the-largest-local-period)
at length K for the original graph only. There are
\((60F)^{|E_{\rm graph}|}\) groups. Assign each group to a vertex
v of largest least period \(p_v\) of the reference fields on
\([-K,3K)\). Within one group fix the words of v and \(U_v\) on
\([-2K,4K)\) in at most \(6KJ\) ways. Then there are only
\(\operatorname{poly}(F)\) possibilities for the neighbors.

Indeed the reference offsets at v lie in \([0,K)\) and now
read this same extended word. Their positive differences are
periods of the reference field on \([-K,3K)\) by overlap.
If \(p_v>K/F\), there are at most \(F+1\) such offsets by
spacing, so we can fix one and use the neighborhood bound.
More explicitly, on each edge incident to v there are at most
\(2F+1\) shifts relative to this offset, giving the neighbor.
If \(p_v\le K/F\), all the v offsets are congruent modulo
\(p_v\) by distinct rotations of the primitive period block.
For each neighbor u the incident shifts therefore fix the u
reference offset modulo \(\gcd(p_u,p_v)\). The same joint
factor count as in the cover proof gives
\(p_u/\gcd(p_u,p_v)\le F\). This leaves at most F residues
modulo \(p_u\), enough to specify its K-word. This proves
the claim in both cases.

## Choosing the cuts

Fix h attaining D. Choose \(\eta<1/8\) so small that
\(\log_2\binom{n+w+1}{w+1}<\epsilon n/4\) for large n.
By (2) all but \(o(n^2)\) ordered mask pairs have score at
most a common \(F=2^{o(n)}\), taking the threshold to zero
on the normalized log scale sufficiently slowly. All but
\(o(n)\) individual masks have score at most F. If \(h<3w/5\),
take a good right edge between \(h+1\) and \(h+w/3\).
A prefix of length at most w at the start and this right mask
replay the target using zero left flux by
[ordinary strip replay](rank-spread-edges.md#the-two-exterior-edges-of-a-strip).
This contradicts the choice of h. Thus \(h\ge3w/5\), which
leaves room for the entire left band at large n.

Choose two left cuts independently and uniformly in the integer
intervals
\[
           [h-w/2,h-3w/8],\qquad [h-w/4,h-w/8].
\]
If \(n-h\le w/4\) take \(r=n\), otherwise choose r independently
in \([h+w/8,h+w/4]\). In each case the chosen strips include
both target edges. Use as graph parts the two left bands in
(6) and the singleton r when internal. Join all vertices from
different parts, and none within parts. With probability
\(1-o(1)\) every graph edge is good, by independence, (2) and
fixed b.

For a center in the first band use as extra word the endpoint
code at the **second** cut. For a center in the second band or
at r use the code at the first cut. Thus each neighborhood,
including its center, provides all the masks in (6) for the
chosen code. This also works with a constant right boundary.
Call the maximum score of a center and its assigned code J.
For a good graph the conditional bound at \(K=k+4n+6\), applied
to starts shifted back by \(2n+3\), and (7) give
\[
       D\le (4n+7)\operatorname{poly}_b(F)\,
                  2^{2b+2}\binom{n+w+1}{w+1}J .
\]
This holds uniformly in k after dividing by k, with the number
of vertices absorbed into the polynomial. Hence on every good
graph \(J\ge2^{\epsilon n/2}\) at large n.

There are at most \(4b+11\) centers. Each specified center
and its assigned cut are independent uniform choices from two
intervals of size at least \(w/9\), allowing a fixed translation
of the center. For large n their distances lie between \(w/32\)
and w. By a union bound the probability of hitting a pair in
(4) is at most \(81(4b+11)/w^2\) times the number of such pairs
at those distances. Since this probability tends to one, (3)
follows.

## Predicting the last site

One can take a minimum in (4) and (5) over the following
replacements of \(Z_l\), **separately for each pair** \(l,i\).
On any tick outside the case of a positive entry with
\(a,d\ge b\), allow an arbitrary symbol. On the other ticks
take a prediction \(\widehat Z\in[0,w]\) and read
\[
                        Z_l-\widehat Z\pmod{w+1}
\]
instead. The prediction can be an arbitrary function of the
ordinary mask band in (6) on a window of radius \(2n+2\) about
that tick, together with the center mask \(M_i\) there. Use
one function for all ticks of the pair. For instance one can
choose the most frequent code separately for every such context
among the ticks requiring a reading.

Indeed the replay consults this extra word only in the third
case, where it knows it needs an answer. At that point all the
inputs to the predictor have already been supplied as ordinary
mask words. The conditional bound permits a separate extra word
for each possible center. It also permits different choices
when several graphs use the same pair. In particular any
prediction rule determined by the rest of the lap can be used
provided its evaluation at a tick uses only the stated context.
This test can ignore every endpoint correctly predicted by
local masks, keeping zeros in those positions.
