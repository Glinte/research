# Ordinary comparisons at distances three through twenty-two

Use the packed inverse lap with \(M_i=[x_{i-1}>0][x_i>0]\)
on the internal edges \(1\le i<n\). For any periodic word W
let \(E(W)\) be the maximum distinct cyclic k-factor count
divided by k. Include one in each maximum below. Put
\[
  F=\max_{3\le j-i\le22}E(M_i,M_j),\qquad
  Q=\max_{3\le j-i\le22}E(M_i\oplus M_j).
\]

**Theorem.** At both parities,
\[
           \max_h E(M_h,M_{h+1})\le\operatorname{poly}(F),
           \qquad F\le\operatorname{poly}(Q).
\]
Thus \(\log Q=o(n)\) suffices for deterministic subexponential
counting from n alone by the [two-edge theorem](rank-local-pairs.md).
The tests are ordinary unshifted binary XORs. One can omit all
pairs at distances one and two. The growth estimate remains open.

The [two-hole reconstruction](rank-mask-two-holes.md) leaves a
[bit that can be ambiguous locally](rank-mask-relay.md).
Here we count the branches of a tree of possible histories.
Two masks can hide a choice, but when the choice is made the
two histories must disagree at several edges. The projections at
those edges restrict the entire preceding history.

## Two tools for counting words

Use reverse order on the ticks, so the first letter is at some
inverse time t, the next at \(t-1\), and so forth. Reversing a
joint word preserves E.

1. For a fixed graph with no isolated vertices, put a periodic
   word at each vertex and suppose each edge has joint score at
   most F. For each k one can assign **one vertex v to every
   start**, so among starts assigned v there are at most
   \(k\operatorname{poly}(F)\) k-words on v and all its neighbors
   together. This is the intermediate conclusion in the
   [neighborhood lemma](rank-mask-bidirectional.md#a-bound-using-neighborhoods-in-a-graph).
   Group by the chosen factors and shift bins on all edges.
   Choose v of largest local period in each group. Its reference
   offset has k choices and each neighbor then has at most
   \(2F+1\) possible k-words. There are polynomially many groups
   since the graph is fixed. No decoding from the neighborhood
   is needed for this assertion.
2. A special d-factor is one that admits two different next letters.
   Any word of score F has [at most \(18F^2\) special factors](rank-block-breaks.md#how-many-words-can-branch-at-a-given-length)
   at **each** length d. In particular, if two samples on an edge
   agree up to length d and differ in one of the next five letters,
   their common d-prefix has at most \(90F^2\) possibilities.
   It is a prefix of a special factor of length d through \(d+4\).

We will also use a different estimate when only a collection of
length-k words is available. Organize their prefixes in a tree,
with one leaf per distinct word. The total number of nodes with
at least two children is at most the number of leaves. This sum
is over **all** depths. We will apply it to the neighborhood in
the first tool, even though its starts may depend on k.

## A discrepancy at a missing mask

Let
\[
                 L_i=\{i-3,i-2,i-1,i+1\}\cap[1,n-1].
\]
The [single missing mask rule](rank-mask-interpolation.md#a-two-tick-backward-recurrence)
has two consequences.

* A d-prefix on \(L_i\) gives the d-prefix of \(M_i\) up to
  constantly many possibilities. One can supply a constant
  number of missing boundary letters.
* Fix the few initial bits of the decoder at this start. If two
  \(M_i\) words disagree at offset r, one of the masks in \(L_i\)
  must differ by offset \(r+2\).

For the second assertion, give the supports at the start and one
tick later in inverse time, including those of the left neighbors.
To compute \(S_{i-1}\), start the backward fill with the indicator
that the site is occupied with its left neighbor absent.
On a hit use the [positive wait test](rank-mask-marks.md)
to determine whether the fill continues into the preceding gap.
It uses only the masks entering \(i-1\) and \(i-3\) and at most
two ticks of lookahead in reading order. Stop the fill at a hit
entering \(i-2\). The head is always positive and \(S_1=M_1\).
At site i the backward recurrence uses the next two supports
of i in inverse time and the already decoded left support.
This gives \(M_i\) through r with the stated margin.
We fix all such initial bits together on the bounded interval
used below, at constant cost.

## Counting the branches

It suffices to treat \(n\ge34\), since smaller laps have bounded
length. For a target pair \(h,h+1\) take the window of internal
edges
\[
                   W=[h-12,h+10]\cap[1,n-1].
\]
Join any two indices at distance at least three. Every edge
has score at most F. Apply the first tool at length k and fix
a class assigned v, further split by the initial bits above.
Write
\[
        U=\{j\in W:1\le |j-v|\le2\},\qquad V=W\setminus U .
\]
The length-k projection onto V has at most
\(k\operatorname{poly}(F)\) words. If it contains both targets
we are done. Otherwise \(h-2\le v\le h+3\).

Make the prefix tree for the **whole** W in this class. At a
branching node of depth d take two samples with different next
letters. Choose a coordinate i of disagreement at offset d.
The last four levels may always be omitted from this argument,
since restoring them multiplies the number of leaves by at most
\(2^{4|W|}\). Assume \(d+4<k\).

**Far from v.** If \(|i-v|\ge5\), the projected node on V
is itself branching in the tree of length-k projections onto
V. There are at most \(k\operatorname{poly}(F)\) such projected
nodes in total, including their depths. At any one projected
node, each missing \(j\in U\) is at distance at least three
from i. The d-prefix on \((M_i,M_j)\) is special, so there
are at most \(18F^2\) possibilities for it. Multiply over at
most four missing indices and sum over i. This bounds all
branches of this kind by \(k\operatorname{poly}(F)\).

**Near v.** Now \(|i-v|\le4\). By the discrepancy rule a
second index \(j\in L_i\) differs by \(d+2\). Since the samples
coincide on W before d, this difference lies in \([d,d+2]\).
If \(j=i-3\), apply the rule to j too. It supplies a third
different index \(z\in L_j\) with disagreement by \(d+4\).
All queries are inside W or at a known exterior. In particular
\(h-6\le i\le h+7\) and the farthest left query is \(i-6\).

For each chosen differing index **all** edges incident to it
now have at most \(90F^2\) possibilities for their d-prefixes
by the second tool. This is true even when the other end first
disagrees earlier in the five-letter window. Thus the d-prefixes
of all the differing indices and of every index at distance
at least three from one of them cost \(\operatorname{poly}(F)\)
choices altogether.

The indices left over can be filled from left to right with
the single missing mask rule.

* For two adjacent differing indices \(u,u+1\), only \(u-1\)
  and \(u+2\) can be missing.
* At distance two only the intervening index can be missing.
* In the case \(j=i-3\), if \(z=j+1\) only \(j+2\) can
  be missing. If \(z<j\), the extreme differing indices
  are at least four apart, leaving at most one missing index.

For each hole the three preceding masks have already been
supplied and the following one is available. All of these
lie in W before clipping to the physical boundaries.
The rightmost possible query is \(i+3\). Consequently at
each d there are at most \(\operatorname{poly}(F)\) near
branches. Summing over d costs a single factor k.

Both cases together give \(k\operatorname{poly}(F)\) branching
nodes. The alphabet has bounded size, so the same estimate holds
for leaves. Sum over the constantly many classes and project
onto the targets. This proves the first inequality.

## Binary comparisons

Repeat the [six-mask orientation argument](rank-mask-orientation.md#reading-an-individual-mask-from-xor-scores)
for each internal mask h, taking two blocks on one side at distances
\(3,\ldots,8\) and \(11,\ldots,16\). Such a side exists for
\(n\ge34\). Each distance from h and each distance between
blocks lies in the tested range. The argument bounds
\(E(M_h)\) by a polynomial in Q. The
[first disagreement lemma](rank-block-breaks.md#counting-first-disagreements)
applied to two individual masks and their XOR then gives the
second inequality.

The [checks](test_rank_mask_branching.py) enumerate the graph
cases with both physical boundaries, test the reverse-prefix
implication on all Catalan cycles through width nine and check
it at additional packed widths.

    python3 -m pytest -q test_rank_mask_branching.py test_rank_mask_interpolation.py
