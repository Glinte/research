# Simple unordered sums can hide every individual word

Let \(g(W)\) be the maximum number of distinct nonwrapping k-factors
of W divided by k, with minimum one. Even a **constant** bound on
all \(g(X_i+X_j)\) for distinct i and j gives no comparable bound
on a typical difference, an individual word, or two sums taken
together. This concerns arbitrary simultaneous words. The
[packed sum criterion](rank-charge-sums.md) uses additional
properties of the dynamics.

For each \(n\ge3\) and \(p\ge2\) there are n binary words on a
common cycle of length \(4np(p+1)\) satisfying

\[
\begin{aligned}
 g(X_i+X_j)&\le 14 &&(i\ne j),\\
 g(X_i),\ g(X_i-X_j)&\ge p/2 &&(i\ne j),\\
 g\big((X_i+X_j,X_s+X_t)\big)&\ge p/2
                &&(\{i,j\}\ne\{s,t\},\ i\ne j,\ s\ne t).
\end{aligned}
\]

All bounds hold for cyclic scoring too. One can choose
\(p=2^{\lfloor n/2\rfloor}\), for example. All the lower bounds
use the **same length**. Any nonempty joint list of original
words inherits an individual lower bound by projection.
There is also a signed version with no two adjacent nonzero
sites, zero total and uniformly bounded partial sums.

## A different exceptional site in each segment

Write \(q=p+1\), and use n segments of length \(4pq\), one per
site v. Within every segment, numbering ticks from zero, put
\[
             A(t)=[2p\mid t],\qquad B(t)=[2q\mid t-1].
\]
The two indicators have disjoint supports. In segment v take
\[
                X_v=A+B,\qquad X_i=1-A\quad(i\ne v).
\]
Each pair sum equals \(1+B\) on the two segments indexed by
its sites and \(2-2A\) everywhere else. Consecutive segments
of the same kind continue the same periodic word, because
the segment length is divisible by both periods. A periodic
word with one exceptional letter per period has at most
\(k+1\) different k-factors. For k below the period specify
the position of that letter or its absence. Otherwise use the
starting residue. At most four boundaries separate different
kinds of segments, adding at most \(4k\) cyclic starts that
cross a boundary. This gives the claimed upper bound with room
to spare.

In segment v consider the \(pq\) starts \(2d\) for \(0\le d<pq\).
All factors of length \(2q\) there stay in this segment. Knowing
the A and B factors determines d modulo p and modulo q, hence d
by coprimality. Each of the following readings suffices.

* \(X_v\) gives A at even offsets and B at odd offsets.
* \(X_v-X_i=2A+B-1\) gives both indicators.
* Given any two distinct pairs, choose v in their symmetric
  difference. The pair containing v gives B and the other gives A.

Thus each reading gives at least \(pq\) different factors, as
claimed. The segment may depend on the target. For instance,
the two sum words on \(\{v,i\}\) and \(\{v,j\}\) already have
large joint score, even though their individual scores are
small. This blocks an attempt to apply the
[two-list lemma](rank-charge-pairs.md#two-alternative-lists)
by first inferring low joint scores of overlapping sums purely
from the individual sum bounds.

## Signed words with separated events

The following variant works for sums of **any one fixed arity**
\(2\le h<n\), including pairs at \(h=2\). Number sites from zero,
order the segments by parity of v, and write \(c_{iv}=[i\equiv v
\pmod 2]\). In segment v use
\[
           X_v=(h-1)(A-1)+B,\qquad X_i=c_{iv}-A\quad(i\ne v).
\]
For \(A=0\) only sites of the same parity as v can be nonzero.
For \(A=1\) we have \(B=0\), so only the opposite parity can be
nonzero. At \(h=2\) all letters are in \(\{-1,0,1\}\).

For a set S of h sites, the sum is
\[
 \sum_{i\in S}X_i=
 \begin{cases}
     \sum_{i\in S}c_{iv}-hA & v\notin S,\\
     \sum_{i\in S\setminus\{v\}}c_{iv}-(h-1)+B & v\in S .
 \end{cases}
\]
There are at most four periodic words according to the parity
and membership of v. The two parity boundaries and at most
\(2h\) boundaries of membership give at most \((2h+2)k\)
crossing starts. Thus every such sum has score at most
\(2h+10\). For any two different sets of size h the same
symmetric difference argument reads both periods. On segment v
the individual \(X_v\) and the difference
\[
                 X_v-X_i=hA+B-(h-1)-c_{iv}
\]
also read both periods. All three lower bounds remain \(p/2\).

Finally choose any fixed positive spacing D. Replace each letter x
simultaneously by the \(2D\) letters
\[
                    x,\quad 0^{D-1},\quad -x,\quad 0^{D-1}.
\]
This preserves the spatial support restriction and puts at least
D ticks between successive nonzero events at any site. Each
coded word sums to zero, with partial sums bounded in absolute
value by \(h-1\) from a block boundary. Coding commutes with sums
and differences. At length k a coded sum factor is specified by
its starting offset in a block and an original sum factor of
length \(\lceil k/(2D)\rceil+1\), keeping the scores bounded
for fixed h and D. The aligned lower bounds become \(p/(4D)\)
by taking factors of length \(4Dq\). These restrictions are
still insufficient for an implication between the scores of
arbitrary words. No realization as a packed trajectory is asserted.

The [finite checks](rank-sum-words.py) compare cyclic factors at
every length until the classes of starts stop splitting, and
check the aligned lower bounds for every indicated reading on
six sites at \(p=4\).

    python3 rank-sum-words.py
