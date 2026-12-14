# Predicting without the initial right support at most first hits

Work on the inverse packed lap, from the root up to its
first return. We can bound the four predictions at every
width by one edge word per site, omitting the initial
right support u on every episode except the first one
after certain transitions. This leaves two checks on
visible episodes. The schedule for both checks can now
omit u.

The [window counter](rank-product-windows.md) bounds the
cost of those checks. For prediction we can also
[separate the wait lengths](rank-flux-erasure-split.md)
and keep just a [subsequence of them](rank-wait-subsequence.md).

## A score using waits and two length tests

Use [the collision notation](rank-flux-tokens.md#results)
at each receiving site. The incoming mask A is one when
the site and its left neighbor are both occupied. Each
occupied episode starts with h particles and consists
of a ticks without a collision followed by b consecutive
collisions. Its right support is u at birth and T just
after the episode, with T equal to the next u. A discharge
is an occupied tick with zero right support. Call an
episode visible if \(h>1\) or u is one. Write V for this
bit and put
\[
             P=[a>0],\qquad Q=V[a+b>1],\qquad W=V[a+h>1].
\]

Label only the first hit of each run of A with
\((P,Q,W)\). Let F be the largest number of distinct
nonwrapping length-k factors divided by k over these
separate labelled edge words and all positive k, with
minimum one. As in the [earlier bound](rank-flux-tokens.md),
small means having a concatenation grammar of size
polynomial in n and the indicated score.

**Prediction theorem.** Given F, all four
[prediction words](rank-flux-visible.md#restoring-the-tick-tape)
are small separately. The following words are also small
separately, where z counts all ticks strictly between
the previous visible end and the current visible birth
and N counts all silent episodes there.
\[
 \begin{array}{ll}
 (z,a,b,Q,W,N),\quad (z,a,h,Q,W,N)
     &\text{on visible episodes},\\
 (R,a,b,P,Q,W)
     &\text{on all episodes}.
 \end{array}
\]
Here R is the length of the incoming zero gap just before
the b hits. Take gaps cyclically, or split the first
cyclic gap at the root. The full episode word also
determines the true preceding empty length \(R-a\).

We do not claim a small grammar for u together with these
words. For the gap check the bit \([N>0]\) must exclude
u at the next visible birth, which is the transfer bit
at the preceding visible drop. For the last-discharge
check one needs the product of a with the multiple-discharge
flag I. The left input now has the schedule \((z,a+b)\)
with both a and \([N>0]\). The right input has it with
u, I and the discharge data from the
[next site's tick prediction](rank-flux-multi.md#why-the-true-pairings-are-small).
The list of transfer amounts is separate.

The earlier score E with \((u,Q,W)\) labels bounds F by
a polynomial in n and E. Indeed the
[token reconstruction](rank-flux-tokens.md#the-last-run)
gives the complete list of R, b and a with all three of
those fields. Insert the new labels and expand runs by
doubling. The [grammar seam bound](local-history.md#4-bounding-the-number-of-phrases)
then applies. There is also a converse using the prediction
tapes alone. The X tape gives A and the occupied runs,
hence P. It marks silent episodes and large ordinary births.
These determine Q and W, since on an episode with P one
they both equal V, and with P zero they test \(b>1\) and
\(h>1\). This last implication bounds F from the size of
X and does not recover E.

## Fewer places to label

Equivalently keep P and give u on the following runs only.
Use cyclic indices on the full episode list.
\[
                   P_i=1,\qquad
                   (P_{i-1}=0\ \text{or}\ b_{i-1}=1).     \tag{1}
\]
Indeed,
\[
\begin{array}{c|cc}
     &Q&W\\ \hline
 P=0 &[b>1]&T\\
 P=1,\ b>1 &1&1\\
 P=1,\ b=1 &T&T .
\end{array}
\]
For \(P=0\) the only discharge sends \(h-1\).
For \(P=1,\ b=1\), silence gives T zero. In a visible
episode the last tick of the initial wait cannot discharge,
since that would send a positive amount and prevent the
drop one tick later. It therefore increases the pile,
so the drop sends positively. Finally, at any ordinary
episode \(u=[b>1]\). This proves the equivalence in both
directions, since at (1) the missing u equals the preceding
W. The recodings take bounded scans on the list of runs.

P itself is free on gaps \(R\le5\), where it tests even
R by the [short-gap rule](rank-flux-sole.md#a-short-gap-rule).
At even widths P always tests even b and the last row
of the table never occurs. Thus F reduces to the earlier
[visible mark](rank-visible.md#the-bound) up to polynomial
factors. The proof below also covers odd widths with
arbitrarily long silent waits.

## Keep the visible episodes first

Use the [usual grammar operations](rank-multiple.md#three-readings)
and cyclic rotations. The cost bounds use genuine histories
only. A name for the entire list between two delimiters
costs one letter, since each grammar join produces at most
one new completed list. Each value used in a running sum
below comes from a polynomial set of letters. Lengths
have \(O(n)\) bits as the period is bounded by \(4^n\).

Delete every silent episode temporarily, changing its
single A hit to zero. Include its entire duration in the
gap before the next visible one. Retain N with that gap.
We know the deletions because \(V=Q\lor W\). On the
remaining list the two readings of A give
\[
                (z_i+a_i,b_i),\qquad (a_i+z_{i+1},h_i).
\]
The second uses [reflection](rank-gap-odd.md#an-erased-clock),
which preserves a, swaps b with h and Q with W, and
reverses the gaps. Both know the same P, Q, W and the
deletion counts after shifting by one where necessary.

On the outgoing mask C group runs across single zeros.
The groups give exactly the Q intervals, using P on C
at the first hit of each group. Indeed that P belongs
to the site on the right. It is one precisely when the
first C hit is at the current site's birth with u one.
Otherwise the first hit follows the birth by one tick.
The last hit is one tick before the drop. These are the
[group rules](rank-flux-visible.md#moving-a-wait-into-the-preceding-empty-stretch).
Thus C gives the exact duration M of each Q episode
and the distance Z from the preceding Q end to its birth,
excluding the endpoints. This uses P also on C hits
of episodes that are silent at the site on the right.

The [two anchor additions](rank-visible.md#recovering-the-history-of-the-site)
now give both visible summaries. For clarity, at each
Q let w count the intervening visible non-Q episodes,
each of length one with \(a=0\). The A readings give
\(G=Z+a\) and \(J=Z+a_{\rm prev}\) on successive Qs,
respectively. Use
\[
                    G_i-J_{i+1}=Z_i-Z_{i+1}.
\]
Retain \(G+b=Z+M\) shared between forward A and C, and
the common A fields including the lists of intervening
N values. Integration from a true initial Z gives Z,
M and a. The second addition recovers the individual
empty lengths as in the anchor proof. Reverse the entire
forward summary, swapping Q with W, reading b as h, and
shifting the gap data by one position. This gives the
second summary even on length-one episodes whose birth
pile may exceed one. With no Q episodes there can be no
W either by reflection, so both visible summaries are
empty. No joint u or I has been used.

## Reinsert the silent episodes

It remains to recover the durations of the deleted episodes
jointly with the actual hits. We modify the
[first-hit wait proof](rank-flux-waits.md#what-the-sender-can-supply).
It uses I to locate certain groups. The following criterion
locates the same groups using W without knowing I.

At site one all a vanish. At a receiver \(j\ge2\) take as
sender the site \(j-1\). Use the sender's two visible
summaries above. At its Q episodes write M, H for its
duration and birth pile, v for its initial right support
and I for its multiple-discharge bit. Both sender summaries
give Z and z, the gaps since the preceding Q and preceding
visible end respectively. The forward sender has M and
the reflected sender H. Neither needs v or I.

On the original receiver episode list use the two readings
\[
                (R_i,b_i),\qquad (J_i,h_i),
       \qquad R_i=e_i+a_i,\quad J_i=a_i+e_{i+1},
\]
where e is the true empty length. Both readings have
\(P,Q,W\). Group incoming runs across single zeros as
above. One group corresponds to each sender Q. For a group
starting at receiver episode i,
\[
          R_i=Z+2-v>1,\quad P_i=v,\quad a_i=vz.
\]
Every other run in the group has \(R=1,\ a=0\).
Indeed if v is one, the preceding sender episode sent
positively at its drop and the receiver has waited through
the following empty stretch z. No silent sender episode
can have occurred there. These observations also give
\[
                a_i=vZ-K,\qquad K=Z-z.                     \tag{2}
\]
If any visible non-Q episode intervenes, its last such
instance sends positively and forces \(v=1\). Otherwise
\(Z=z\), which proves (2) also for v zero.

### A partition shared without the discharge flags

Retain a group start at i exactly if
\[
              P_i=1\quad\text{or}\quad
              (P_i=P_{i-1}=0,\ R_i>1).
\]
Both receiver readings see this partition, as
\(J_{i-1}=R_i\) in the second case. For the sender the
equivalent rule for **discarding** a start is
\[
    W_{\rm previous\ Q}=0
      \quad\text{and no intervening visible non-Q episode}.   \tag{3}
\]
Indeed a discarded start has \(v=0\) and follows a group
whose last run has P one. That previous group has just
one run and starts with v one, so its sender Q has a sole
discharge. No visible non-Q episode intervenes because
the new v is zero. Hence the previous Q has T zero,
giving W zero. Conversely W zero on a Q forces a sole
discharge with v one and T zero by \(W=I\lor T\).
Without an intervening visible non-Q episode the next v
remains zero. This proves (3). There are no consecutive
discards since a discarded Q has v zero and I one.

Merge every discarded group into its predecessor. Let
successive retained starts be i and j, and put
\(\lambda=j-i\) lifting indices around the seam. Use
one letter per record of runs i through \(j-1\).
Both receiver readings know \(\lambda,v\) and the entire
list of \(P,Q,W\). The forward receiver and each sender
reading share all Z values and the merge flag. Internally
R is always one except for \(R_{i+1}=Z_{\rm merged}+2\)
if there is a merge.

### Attach the hit lengths

Apply [addition](additive-history.md) to the receiver
readings and one sender reading at a time, using
\[
 \left(\sum_{t=i+1}^j R_t-v_j Z_j+v_i Z_i\right)
       -\sum_{t=i}^{j-1}J_t+(K_j-K_i)=0 .
\]
This follows by telescoping \(R_{t+1}-J_t=a_{t+1}-a_t\)
and using (2). Retain the shared fields just listed by
canceling extra coordinates. Retain also the interior
\(b_{i+1},\ldots,b_{j-2}\) and for \(v=0,\lambda>1\)
also \(b_i\) on both receiver readings. At each such
position t the two waits at t and \(t+1\) vanish and
\(R_{t+1}=1\), so \(b_t=h_{t+1}\) by the
[unit-gap rule](gap-transfer.md#restrictions-from-the-preceding-cell).
The third summand gives the successive K differences.
Accumulate them from one true initial K to obtain every
K and hence \(a_i\). Only the distinct K values in the
sender grammar on records are needed as states. All internal
a vanish. In particular we now know I on the first group
of a record. If merged it is zero, otherwise it tests
\(\lambda+1-v>1\), counting the discharges.

With the forward sender keep the M list as a further
shared field with the forward receiver. With the reflected
sender use a [conditional final addition](additive-conditional.md)
to retain \(X=v I b_i\) from the forward receiver.
The reflected receiver knows \(Y=h_{i+v}\) if
\(\lambda>v\), zero otherwise. The reflected sender knows
H and, for a merge, the second H denoted by \(H'\).
Use the [first-discharge identity](rank-flux-waits.md#additional-fields)
\[
                 X=Y-I(H-1)-[\text{merge}](H'-1).
\]
Only the earlier result has to supply I. For v zero the
first discharge is immediate, giving \(Y=H-1\).
For v one and I one the sender gains through the
first \(b_i\) hits, giving \(Y=H-1+b_i\). For v one and
I zero we instead have Y zero unless a merge supplies
\(Y=H'-1\).

The two results have the same basic fields, one with M
and the other with X. The original forward receiver knows
M and X together. The [three-pair lemma](rank-gap-odd.md#synchronizing-the-lengths)
therefore gives all these fields jointly. In a group of
r runs,
\[
                      M=1-v+r+\sum b_t.
\]
All nonfinal hit lengths in each group are available
from the interior list or X. For a merge the first group
has one run, so its b is \(M-1\). Determine each final b
by subtraction.

Each record name now specifies an original forward
receiver slice with R, b and all common flags. Attach
the recovered a only at its first run, using zero elsewhere.
This gives the full claimed word. There is no induction
in the width, since both sender summaries came directly
from the original marked words. Expand empty, waiting
and hit ticks by doubling, using \(W[P=0]\) for large
ordinary births and \(1-V\) for silence. The
[reflection argument](rank-flux-visible.md#restoring-the-tick-tape)
then gives all four predictions.

## Checks on packed laps

The [checker](rank-flux-erasure.py) reads plain A with P on
gaps longer than five at odd widths, and u only at (1).
It checks the table, reconstructs the visible summaries,
compares the two receiver partitions against (3) on
both sender readings and verifies the recovered waits
and hit lengths against literal trajectories. All widths
from 2 through 36 pass.

| Width | Runs | P slots | P ones | u slots | u ones | Merges |
|---:|---:|---:|---:|---:|---:|---:|
| 21 | 5,122 | 790 | 507 | 888 | 407 | 139 |
| 29 | 38,050 | 7,564 | 4,975 | 5,978 | 2,246 | 1,267 |
| 31 | 439,817 | 77,487 | 48,540 | 84,897 | 35,527 | 12,354 |
| 35 | 875,746 | 151,841 | 92,297 | 163,326 | 65,299 | 24,269 |
| 36 | 159,952 | 0 | 0 | 11,522 | 2,309 | 5,852 |

At width 35 the nonhead senders gave 492,999 records.
The checker recovered 63,685 silent waits with positive
a, of which 20,663 needed the correction K. Counts of
marks give no bound here on the factor ratios.

    python3 rank-flux-erasure.py

## Separating F from E on eleven open sites

Both [alignment checks](rank-product-alignment.md) can
have scale one with bounded F even when E grows exponentially.
Use the [three legal pieces](rank-gap-strip.md#three-legal-pieces)
of length 256 and the [palindrome of two pulse trains](rank-flux-separation.md#the-full-gap-list-versus-the-scanner).
For \(k\ge1\) set \(p=2^k+1,\ q=p+2\) and on the
piece indices \(-pq,\ldots,pq\) use
\[
             x_i=[2p\mid i],\qquad y_i=[i=q\bmod 2q].
\]
The two ones never coincide. Use the local strip clock,
starting at the first piece boundary.

Each piece has two visible center episodes with
\(a=57,b=h=2,I=1\). The second has u equal to y.
The first has u zero. In between are two silent ordinary
singletons if x is one, none otherwise. Therefore E
distinguishes all three pieces at the center. From any
\(2q\) consecutive pieces we can recover both starting
residues modulo \(2p,2q\), hence the starting index
modulo \(2pq\). Thus
\[
                       E\ge\frac{2pq-2q+2}{512q}.
\]
In contrast the central F letters depend only on x.
Every site to the left sees only x, and every site to
the right sees only y. At site one its A, pile and
right support are enough even if its left support on
empty ticks varies. These assertions follow from the
[strip projections](rank-gap-strip.md#splicing-the-predictions).
Each of the resulting periodic inputs has just one
exceptional piece in a period, and each piece has both
empty and occupied ticks at every site. Reading P, Q
and W thus takes only bounded context across pieces.
A length-t factor has either a bounded background phase
or one of \(O(t)\) offsets to an exceptional region.
This proves an absolute bound on F.

For the two checks group visible episodes at each site by
their duration m and index modulo four. At the center,
index modulo four separates second episodes of even pieces,
where a preceding silent singleton can occur, from second
episodes of odd pieces, where u can be one. Every episode
has I one there. At each other site, the
[finite check](rank-flux-erasure-strips.py) establishes both
of the following already with m alone.

* No class sees both a preceding hidden episode and a
  positive u.
* In each class either a or \(I\lor\neg(uT)\) is constant.

It checks all 27 triples of legal pieces. The middle piece
contains at least one visible birth at every site, and the
flanks suffice for every preceding gap and following drop
of a visible episode born in the middle piece. Hence the
tests apply to every occurrence on the strip. Each connected
component for a schedule containing m and index modulo four
stays inside a single such class, even at scale one.

The same open left boundary as in the original construction
prevents an extension to a packed lap. This separates
local score conditions only. The checker also counts
distinct aligned E factors through \(k=7\).

    python3 rank-flux-erasure-strips.py
