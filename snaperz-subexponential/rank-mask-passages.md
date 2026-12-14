# Large codes of currents behind identical collision masks

On the packed inverse lap use \(M_i=[x_{i-1}>0][x_i>0]\), with
\(M_0=M_n=0\). Write \(F_i=x_{i-1}[x_i=0]-[x_{i-1}>0]\)
for the current across an internal edge. Use E for the largest
cyclic k-factor count divided by k over positive k. Let
\(D=\max_h E(M_h,M_{h+1})\).

Take a fixed integer \(b\ge1\). At a cut l observe just
\[
                        M_{l-b-1},\ldots,M_{l+b}.              \tag{1}
\]
Use \(b+1\le l\le n-b\). Define \(A_b(l)\) as the largest s
such that there are s disjoint equal-length intervals in one
lap satisfying the following conditions.

* The readings (1) coincide exactly across the intervals.
* The words of \(F_l\) on their interiors have pairwise edit
  distance at least s. Delete \(2n+2\) ticks at **each** end to
  take the interior. Each insertion, deletion or substitution
  of an integer costs one.

Use one if absent or outside the range. There is no comparison
with reflected masks in this statistic.

**Theorem.** Assume the ordinary average bound
\[
             \mathbb E_{i<j}\log E(M_i,M_j)=o(n)                \tag{2}
\]
on distinct internal edges. If \(D\ge2^{\epsilon n}\) along a
subsequence, there are constants \(c,\beta>0\) depending only
on \(\epsilon\) and an interval of at least \(\beta n\) cuts
at each such width with the following property. For **each fixed**
b, at all but \(o(n)\) cuts l of this interval,
\[
                               A_b(l)\ge 2^{cn}.               \tag{3}
\]
The same windows have an additional [restriction on the positions
of the differences](#many-translated-sets-of-passages).

Consequently (2) and
\[
           \inf_{b\ge1}\limsup_{n\to\infty}
               \frac1n\mathbb E_l\log A_b(l)=0                 \tag{4}
\]
suffice for subexponential counting from n alone by the
[two-edge counter](rank-local-pairs.md). The average in (4) is over
internal edges. Both estimates remain open. Condition (2) may also
use [ordinary XOR](rank-mask-xor.md#recovering-an-individual-score).
Indeed, in that proof for any small fixed \(\delta>0\) one can choose
two auxiliary cuts among the first \(\delta n\) with all three
scores subexponential, for all but \(o(n)\) choices of i, by counting
bad pairs. This costs \(O(\delta\log(2/\delta))\) in normalized log
score for an individual mask. Send \(\delta\) to zero and use the
joint bound from two individuals and their XOR.

Compared with counting all possible currents given a mask word, (4)
allows arbitrarily many near copies. The proof aligns large windows
at **different offsets** before comparing their contents.

## A difference must cross the whole strip

Write \(S_j=[x_j>0]\). In the selected windows we will also fix
\(S_l,\ldots,S_{l+b-1}\) on the penultimate tick. This costs at
most \(2^b\) choices. The [witness bit](rank-mask-transport.md#certifying-a-flux-from-the-masks-alone)
\(W_j\) is computed from three successive rows of masks, using only
edges \(j-1,j,j+1\), and satisfies
\[
             [x_j\ge2]\le W_j\le S_j.
\]
Use the [backward rule](rank-mask-fibers.md#which-paths-survive)
\(S_j=W_j\lor(\neg W_{j-1}\land S'_j)\).
Thus the right b sites have common supports throughout the interior
and up to one tick from each end.

Suppose \(F_l(t)\) differs in two windows at an interior time.
Necessarily \(M_l(t)=0\), and the larger sending pile has size at
least two. So \(W_{l-1}(t)=1\) and all senders are positive. The
difference of currents equals the signed difference of their sizes.
It travels on one path from site \(l-b\) through \(l-1\) at t,
through l at \(t+1\), to site \(l+b-1\). At each visited point
the **same signed difference** holds and W is one.

To see this backwards, a right collision on the preceding tick
gives a stay with a known additive increment. With no such
collision the previous pile at the left must have sent a positive
amount in the larger copy. Indeed a previously occupied site
without a right collision would have size at most one now.
This sender has W one, so is positive in both copies, and the zero
collision bit forces the destination to have been empty in both.
Both sent positive amounts since the present site has W one.
This moves the difference left by one in the backward trace.
Forward from t a move into a vacancy cannot lose the difference,
since the destination on the next tick has common support and
is positive in the larger copy. Stays preserve the difference too.
The [path clock](rank-mask-transport.md#following-a-pile) limits
the total path duration to \(2n-2\). The margins therefore suffice.

This is a test on (1) alone. Follow right collisions as stays
and noncollisions as moves, requiring W one at every point.
On the backward leg use the previous right collision at the current
site, moving back to the left on its absence. A simultaneous previous
left hit in the latter case rules out the path. On the forward leg
the first move is across l. A failure at either end certifies that
no two windows with the fixed terminal supports disagree here.
The [checker](rank_mask_passages.py) implements both legs.

## A common strip in many windows

Reduce \(\epsilon\) if necessary to take \(0<\epsilon\le1\) and to
obtain \(k2^{\epsilon n}\) distinct **nonwrapping** k-words of
\((M_h,M_{h+1})\) at some h. Removing the seam loses at most k
words. Mark the first start of every such word and put
\[
  Q=2^{\lfloor\epsilon n/128\rfloor},\qquad G=Q^{\epsilon/16}.
\]
Take \(m=\lfloor\eta n\rfloor\) with \(\eta>0\) so small that
\(\binom{n+3m}{3m}\le Q\).

Call a pair good if its joint score is at most \(2^{o(n)}\),
using a single threshold such that only \(o(n^2)\) pairs fail,
possible by (2). All but \(o(n)\) individual masks have score
at most this threshold. Necessarily \(h\ge2m\) for large n.
Otherwise choose a good individual reading \(M_r\) with
\(h<r\le h+m\). With the initial prefix of length r it supplies
the target all along the interval by
[strip replay](rank-spread-edges.md#the-two-exterior-edges-of-a-strip).
The prefix costs at most Q choices, contradicting the target count.

Consider the candidate cuts \(h-m\le l\le h-\lceil m/2\rceil\).
Choose two disjoint blocks (1) there, and two single masks on
\(h<r\le h+m\). If \(n-h\le m\), use just the constant \(M_n\)
on the right. Require that **every pair from different blocks**
is good, including pairs with a right singleton, ignoring the
constant. From any positive fraction of the candidate cuts two
such blocks and suitable right readings exist for large n.
Indeed random choices from those sets have probability \(o(1)\)
of any bad cross pair by fixed b and the sizes of the sets.
The same is true of overlaps. We will prove (3) at **one** of
the chosen cuts, so the set failing (3) must have size \(o(n)\).

By the [binary tree of marked starts](rank-spread-code.md#finding-many-slots-in-each-window)
there are \(U\ge2^{\epsilon n/2}/4\) disjoint intervals
\([t,t+QL)\) with the same \(L\ge Q(k+n+1)\), each with marks in
at least G different slots \([t+jL,t+(j+1)L)\). We may include
margins of \(5L\) at both ends and keep disjointness. Indeed the
tree gives \(2^{\epsilon n/2}\) nodes on one level before thinning.
Drop at most two at the lap ends and keep every other node.

### Aligning the observations

Use origins \(u=t-a,\ 0\le a\le L/64\), reading on
\(I=[-4L,(Q+4)L)\) relative to u. One can choose an origin for
each interval, a left block and a right reading so that **together**
their words on I, including the designation, have at most
\[
                              O(Q)2^{o(n)}                      \tag{5}
\]
possibilities. The factor Q here matters. Merely bounding the
number of unshifted factors by their length times \(2^{o(n)}\)
would lose an extra factor L.

Indeed take \(K=(Q+8)L\) and form the complete multipartite graph
on the selected blocks, omitting the constant. Apply the
[pair cover](rank-charge-pairs.md#a-small-cover-of-pair-factors)
at scale K to the starts t. The graph has a fixed number of edges.
The templates and shift bins have \(2^{o(n)}\) joint choices.
Within a group choose v of [largest local period](rank-charge-pairs.md#the-largest-local-period).
Write \(o_v\in[0,K)\) for its reference offset, and partition
this range into \(O(Q)\) bins of size at most \(L/64\). Take a
equal to the distance of \(o_v\) from its bin's left end. This
fixes the v reading after shifting.

To check the neighbors, write H for the maximum graph edge score.
If \(p_v>K/H\), the difference of each incident offset from
\(o_v\) has at most \(2H+1\) choices by spacing. Record it.
Otherwise for each neighbor w, \(o_w-o_v\) is fixed modulo
\(\gcd(p_v,p_w)\) by the two shift congruences, and
\(p_w/\gcd(p_v,p_w)\le H\). Record the difference modulo \(p_w\).
This gives every neighbor's word after the **same** shift.
All needed reference positions are inside \([-K,3K)\) since
\(I-a\subset[-K,2K)\) and the original offsets are in \([0,K)\).
Every neighborhood contains a whole left block and a right reading
if needed. This proves (5).

Keep a largest class in (5), fixing l and r. We can also agree on
the penultimate support bits used above. Finally make the same
alignment **independently** for the single reflected word
\(N_l(t)=M_l(-t)\), using origins \(v=t-d,\ 0\le d\le L/64\).
Its score is at most H by reversal and projection, so the same
template and offset binning costs only \(O(Q)2^{o(n)}\) choices.
In total we retain at least
\[
                         U Q^{-2}2^{-o(n)}                     \tag{6}
\]
windows with a single common ordinary observation (1), a common
right mask and a single common reflected word.

## Distance on the remaining current

For each marked slot j use \([jL,(j+2)L)\) relative to u.
It still contains the marked k-word since \(a+k\le L\).
At a fixed j, any prescribed \(2L\)-word of \(F_l\) occurs
on a marked slot at that j in at most Q remaining windows.
Indeed, supply the row on \([l,r)\) at the start of the slot
at cost at most \(\binom{n+2m}{2m}\le Q\) choices. The word of
\(M_r\) there is fixed. These data reconstruct the target word
throughout the slot by forward strip replay. Two marked slots
with the same data would put the later first occurrence in
the earlier interval, a contradiction.

From each window draw an arrow to every other window having
some marked slot whose current word occurs at **any** of the
source's Q slots, allowing also a shift of up to Q ticks at
the source. These queries are inside I. The outdegree is at most
\[
                        Q(2Q+1)\cdot Q\cdot Q.
\]
Use the preceding bound once for each source slot, shift and
destination slot. Ignoring directions, greedily choosing vertices
of minimum degree and deleting their neighborhoods gives an
independent set of size at least (6) divided by one plus twice
this degree bound. It still has at least \(2^{cn}\) members.

In each retained window at least \(G/4\) marked slots can be
chosen with indices separated by four. None of their current
words occurs even at a nearby shift of the corresponding slot in
any other retained window. An edit alignment costing less than
\(\min(Q,G/4)\) must copy one of these disjoint slots intact with
start displaced by at most Q, which is impossible. The slots
are inside the specified interiors. This proves (3), with c
decreased as needed. The identity of the selected l may depend
on the two candidates, but any positive fraction of failures
would have allowed us to choose both candidates from the failures.

## Many translated sets of passages

On the interior enumerate zeros of the common \(M_l\) in order.
Use q for the index of a zero, with time \(t_q\) relative to u.
Let S be the set of indices where the current varies across the
selected windows. It is contained in the set passing the two-sided
path test above. There are an integer \(\Delta\ne0\) and sets J
and B each of size at least \(2^{cn}\) with
\[
                         J-B\subseteq S\cup(S-\Delta).          \tag{7}
\]
Moreover the sets \(\{j-d,j-d+\Delta:d\in B\}\) for distinct
\(j\in J\) are disjoint, even with gaps of at least L ticks in
ordinary time. Thus each of exponentially many separated regions
has to accommodate the **same** set of offsets, with a choice
of two translates at each position. This further necessary
condition concerns the pattern of actual differences.

For the proof list the zeros of the common reflected word in
order and let V be the corresponding lengths of following runs of
ones, including lengths zero. In a particular window w the
[emission rule](rank-spread-edges.md#the-two-exterior-edges-of-a-strip)
maps the ordinary zero at \(t_q\) to the reflected zero at
\[
                   t_q+(u-v)+n-P_l(u+t_q),
              \qquad P_l=\sum_{i<l}x_i.
\]
Successive ordinary zeros give successive reflected zeros, so
for a constant integer \(s_w\) depending on the window, wherever
the reflected emission fits in I,
\[
                     F_l(u+t_q)=V(q+s_w).                      \tag{8}
\]
We only use positions with room for the emission. Their reflected
times differ from the ordinary times by at most \(L/64+n<L/16\).
Conversely every reflected zero away from the ends comes from
one ordinary zero with the same bound on displacement, since the
clock partitions the infinite periodic word into emissions.
Thus for \(0\le t_q<(Q+1)L\) the translated index
\(q+s_w-s_z\) exists for every z and has time within \(L/8\)
of \(t_q\), by using the same reflected zero in both windows.
There is ample room for the next zero in (8) since each emission
has length at most \(n+1\).

The shifts \(s_w\) are all distinct, since equal shifts would
give identical currents on the marked slots. Use their set for B.
Fix two windows A and C and take \(\Delta=s_C-s_A\).
In each of the separated marked slots of A choose a mismatch
against C. It occurs at a zero q of \(M_l\). Put \(j=q+s_A\)
in J. Then \(V(j)\ne V(j+\Delta)\).

For every w put \(a=j-s_w,\ d=j+\Delta-s_w\). Both indices
have times within \(L/8\) of the mismatch. The current in w
at a differs from that in w at d. But the current in C at a
equals the current in A at d since \(a+s_C=d+s_A\).
Thus at least one of a and d belongs to S. This proves (7)
and the separation follows from the spacing of the chosen slots.

## Short repetitions cannot account for the differences

The same selection can require **exponential least periods**
in both ordinary time and the list of noncollision ticks. More
precisely, for each selected slot j put
\[
  I_j=[(j-1)L,(j+3)L),\qquad H_j=[(j-2)L,(j+4)L).
\]
The common reflected word on \(I_j\) has least period greater
than \((n+1)Q\). In **every** selected window the current word
on \(H_j\) has least period greater than Q. This last assertion
also holds after deleting all collision ticks from that word.
In particular there are exponentially many disjoint such
intervals, by taking every eighth marked slot in one window.

To prove the reflected requirement, discard some windows just
after (6). If the common reflected word has a period
\(p\le(n+1)Q\) on \(I_j\), the current on slot j of length
\(2L\) has at most \(p(n+1)\) possibilities. Give the residue
of \(u-v\) modulo p and the initial prefix mass at l. This
determines the reflected data needed for the slot, since the
common ordinary mask is given and the reflected clock and its
lookahead fit within \(I_j\). Therefore at most \(p(n+1)Q\)
windows have a mark in slot j by the same strip replay bound.
Discard those windows for every such j, losing at most
\((n+1)^2Q^3\) windows in total. This is negligible in (6).

Now the emission from each current letter f is empty for
\(f=-1\), and \(0\,1^f\) otherwise. The concatenated emissions
from \(H_j\) cover \(I_j\), since the clock differs from relative
time by at most \(L/64+n\). A period at most Q in either version
of the current word would give a repetition of the emissions
from one period, possibly with a partial last copy. The repeated
block is nonempty because the emissions cover \(I_j\), and its
length is at most \((n+1)Q\). This contradicts the reflected
requirement.

## Finite checks

The [tests](test_rank_mask_passages.py) check path transport,
the change to zero indices and the translated mismatch argument.
For a simpler one-sided measurement, give only \(M_{l-b-1},\ldots,M_l\)
from \(2n+1\) ticks before the query through one tick after it.
Maximize b for which the same observation at the same l has two
different query currents. The following are exact packed examples.

| n | Maximum b | Edge l | Two inverse phases | Currents |
|---:|---:|---:|---:|---:|
| 27 | 3 | 26 | 2441, 2806 | 1, 0 |
| 31 | 5 | 27 | 13278, 13583 | 0, 1 |
| 37 | 6 | 26 | 75171, 75467 | 0, 1 |
| 42 | 11 | 31 | 87170, 98584 | 2, 0 |

At width 42 the current difference travels on a path of 19
occupied points across the eleven sites. For (1) with b one
and temporal margins \(2n+1\) on **both** sides, pointwise
ambiguity occurs on [short Catalan cycles](test_rank_mask_centered.py)
and on the [packed lap at width 49](rank-mask-centered.md).
The latter has 52 different current positions in a common strip
of 555 ticks, but gives only two words and both are periodic.

To repeat the one-sided measurement use

~~~python
from rank_mask_passages import widest
from test_rank_block_mass import lap

for n in (27, 31, 37, 42):
    print(n, widest(lap(n)))
~~~

These checks do not estimate the asymptotic size of (3).
