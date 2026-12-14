# Independent choices inside one packed orbit

Let M be the number of productive vertices in the
[chronological graph](rank-gap-leaves.md) of the packed lap,
and let p be its ordinary period. A separation between the two
growth rates forces a very particular pattern on that **same
lap**. It involves repeated long intervals, with the entire
history of a prefix fixed and several adjacent groups on its
right varying independently.

**Theorem.** Suppose \(M=2^{o(n)}\) and on a subsequence
\(p\ge 2^{\epsilon n}\) for some fixed \(\epsilon>0\). Fix
any integers \(h\ge1,\ m\ge2\). At every sufficiently large
width on this subsequence there are ranks
\[
             a_0<a_1<\cdots<a_h\le n
\]
and \(m^h\) disjoint intervals of L outputs each, where
\(L\ge\sqrt p\), with the following properties.

* The first \(a_0\) positions have exactly the same history on
  every interval. Their rows are all distinct within an interval.
* Each group \(a_{i-1}+1,\ldots,a_i\) has m different histories.
  All combinations occur, once each in the chosen intervals.
  Their positions are in the original coordinates.
* All the cuts \(a_0,\ldots,a_h\) stay free throughout each
  interval, ignoring a missing exterior. Each group evolves in
  isolation. A **single** period \(Q\le p^{1/32}\) works for
  every one of the \(hm\) group histories.
* The starting times are a constant plus the sum of h offsets,
  each depending only on the choice at that group. The first
  group can even have exponentially many choices if the common
  period is required for just m of its choices. Each additional
  choice individually still has period at most \(p^{1/32}\).

In particular, subexponential M together with the exclusion of
even one fixed size of this product would suffice for
subexponential counting by ordinary sweeps. For example, when
\(h=m=2\) it would suffice to exclude a square of four long
windows, with two independently varying right groups. One can
also restrict to windows selected by the graph as defined below.
The [phase choices across inputs](rank-gap-branch.md) do not
supply such a product within one trajectory.

A quantitative form is useful. If the graph has no such product
with h groups and m choices per group, then
\[
     \log_2 p \le C_h
          \big((mn)^h\log_2(2m(M+1))\big)^{1/(h+1)}.          \tag{1}
\]
Here absence refers to the basic m choices, with no requirement
of additional choices. The two unresolved issues are growth of M
and ruling out the products at some fixed size.

## Copies at offsets

Write \(w(x)\) for the width of a vertex x and \(l_x\) for the
number of cut-one leaves below it. Use the direction from a child
to its parent. The \(N(x,z)\) paths from x up to z correspond
to copies of x in the ordered leaf expansion of z. Each gives a
different start offset d in that expansion, since occurrences
of x cannot be nested and the child intervals partition their
parent interval. For concatenated paths the offsets add.

Recall the [leaf interval decomposition](rank-gap-tapes.md).
Through all \(l_x\) leaves the first \(w(x)\) positions are fixed
by x, and its exterior cut stays free. These prefix rows are
distinct in the interval. This is immediate at a leaf. Otherwise
the prefix ending at the **cut** of x evolves in isolation up to
a closing advance to a new maximum. Repetition would prevent that
first hit. The same distinctness applies to z.

On a copy of x inside z consider just ranks
\(w(x)+1,\ldots,w(z)\), called the strip of this path. Its row
at any common offset in the x interval distinguishes all the
paths. Indeed the full prefixes through \(w(z)\) are distinct
at the corresponding leaves of z, and agree through \(w(x)\).
Both exteriors of the strip remain free. At each edge of the
path the newly included ranks are precisely the right pieces
of the parent on its leaf interval. Thus the strip is a list of
independently evolving pieces over these \(l_x\) ticks.

Each normalized piece of r particles has an isolated period
bounded by \(\operatorname{Cat}(r)\le4^r\). Take the least common
multiple over the pieces of the path. This gives a period of
the positions on the copy, bounded by
\[
                         4^{w(z)-w(x)}.                       \tag{2}
\]
If the bound is at most \(l_x\), all the pieces have made a
joint revolution on the interval. Even the step across the
period seam is free at each separating cut because the independent
outputs return to the free initial configuration. Equivalently,
at the seam the left side stays strictly below the contact
threshold. Thus the strip itself repeats on its isolated orbit.
The same reasoning applies whenever the actual common multiple
fits. For shorter intervals we need only the periodic extension
given by the individual pieces.

## Finding a chain with many paths at each step

All logarithms in the proof have base two. Put
\[
      S=\log p,\qquad g=\log(2(M+1)),\quad
      s_0=S/4,\quad W_0=n,\qquad
      W_i=\frac{s_{i-1}}{16m},\quad
      s_i=\frac{s_{i-1}^2}{512m W_{i-1}} .
\]
We may assume \(s_h\ge 8(g+\log m)\), since otherwise (1)
already holds. Indeed \(s_i/W_i=s_{i-1}/(32W_{i-1})\),
so \(s_h=c_h S^{h+1}/(mn)^h\) for a positive constant depending
only on h. We use \(S\le2n\), so the s decrease and all the
chosen \(W_i\) are at least two.

Two path counting operations will be used.

1. With at least \(2^s\) paths from a fixed start to a fixed end,
   take the first vertex y on each path having at least \(2^{s/2}\)
   paths from the start. Fix the edge entering y, losing at most
   \(2g\) bits since there are at most \((M+1)^2\) choices.
   Before this edge each fixed tail from y can have fewer than
   \(2^{s/2}\) initial paths. Hence we can choose y with at least
   \(2^{s/2-2g}\) paths remaining above it. This works also
   with a formal start linked to every leaf and formal end
   above all sinks.
2. On a path family of width difference at most \(W_{i-1}\),
   split the integer ranks into B consecutive bins of at most
   \(\lfloor W_i\rfloor\) ranks each. Include both endpoint
   ranks. One can take \(B\le 4W_{i-1}/W_i\). Specify the
   first and last vertex in each visited bin, using empty
   markers for the other bins. At most \(2g B\) bits suffice.
   All intervening edges between bins are now fixed. If the
   family had at least \(2^t\) paths then **one** bin contains
   endpoints with at least \(2^{t/B-2g}\) paths between them.
   This follows by multiplication of the within-bin counts.

Start with all p paths. The first operation gives a vertex
with at least \(\sqrt p\) leaves and at least \(2^{S/2-2g}\)
continuations. Fix a sink at a further cost at most g. The
resulting pair has at least \(2^{s_0}\) paths. Pinning the sink
also removes the formal end.

Use operation 2 to find a pair \(x_0,x'\) of width difference
at most \(W_1\) and with at least \(2^{s_1}\) paths. The lower
endpoint has \(l_{x_0}\ge\sqrt p\). In general, given a pair
of width difference at most \(W_i\) and at least \(2^{s_i}\)
paths, first apply operation 1. In the remaining upper part
apply operation 2 with the next bin size \(W_{i+1}\). The
logarithm of the path count in the chosen bin is at least
\[
          \frac{s_i/2-2g}{4W_i/W_{i+1}}-2g
                    \ \ge\ s_{i+1}.
\]
This follows from \(s_i\ge8g\) and \(s_{i+1}\ge8g\). The
first bin selection has still more paths available. Retain the
whole lower segment up to the **start** of the chosen bin's
pair, so it has at least \(2^{s_i/2}\) choices. Drop the
unused tail above the chosen pair.

Continue until h segments have been obtained, taking the last
pair as the entire last segment. Thus for \(1\le i\le h\),
\[
 \log N(x_{i-1},x_i)\ge s_i/2,\qquad
          w(x_h)-w(x_{i-1})\le W_i .                          \tag{3}
\]
All combinations of paths on these successive segments are
valid by the unique backwards lift of the [root graph](rank-gap-root.md).
Taking \(a_i=w(x_i)\) gives the promised ranks.

## Aligning the choices in time

A choice on a lower segment changes the phase at which all
higher groups are seen. This is why a plain product of path
counts does not immediately give a product of rows.

Select paths starting with the highest segment and working
down. When reaching segment i take the least common multiple
of the periods of all already selected strips. By (2) and (3)
its logarithm is at most
\[
       2m(w(x_h)-w(x_i))\le 2mW_{i+1}=s_i/8
\]
if \(i<h\), and is zero for the top segment. Restrict segment
i to one residue class of its start offsets modulo this common
multiple. At least \(2^{3s_i/8}\) paths remain, so we can take
m of them. At the bottom we can retain the whole class before
choosing the m for the common period test.

In one occurrence of \(x_h\), start each interval at the sum
of its selected offsets relative to the first leaf. Its length
is \(L=l_{x_0}\). The history of group i is its chosen strip
shifted by the sum of the **lower** offsets. This shift is
fixed modulo the strip's period. Thus no other choice affects
its history. To check distinctness of the m histories, hold
the lower choices fixed and use distinctness of strips at
that common offset. All exteriors are free by nesting. The
common period across the chosen strips is at most
\(4^{m W_1}=2^{S/32}\). The extra bottom choices have the
same individual bound from (2). This proves the theorem.

## The product can be required inside an arbitrary long window

Assume \(M=2^{o(n)}\). In **every** interval of at least
\(2^{\delta n}\) consecutive packed outputs, for any fixed
\(\delta>0\), we can find such a graph product for all
sufficiently large n. In this statement replace p in the length
and period bounds by the span T of a whole vertex contained in
the interval. One can take
\[
                  T\ge\frac{2^{\delta n}}{(2n+1)M}.
\]

Indeed partition the interval into maximal vertex occurrences
contained in it. At each depth at most two parent intervals
are cut by its endpoints. There are at most M children per
parent, since the children are distinct. Include up to M whole
sinks. Thus at most \((2n+1)M\) parts suffice. A largest part v
has at least the stated span. Apply the proof with v as sole
sink, using just its descendants and \(p'=l_v=T\) paths. This
also explains why no hypothesis on p is needed for this version.

## A weaker test suffices to count by merging

For every nonleaf v let \(H_v\) count the distinct **joint**
rows of its right strip, from rank one past its cut through
\(w(v)\), during its leaf interval. This is the smaller of
\(l_v\) and the isolated period of that strip. Set
\(H'=\max(1,\max_v H_v)\). The [piece bound](rank-gap-tapes.md)
implies
\[
                          J\le\operatorname{poly}(n) M H',
\]
since the period clipped at the span of any individual piece
costs at most the distinct rows of the whole strip. Using the
joint strip simplifies the measurement here.

In the search for products impose the following extra requirement
on the highest vertex z used in the chain. For some **strict**
ancestor v of z, require
\[
                              H_v\ge l_z^2.                    \tag{4}
\]
Thus a further group to the right, outside the h chosen groups,
must have at least the square of the *entire* z span in distinct
states during v. In particular \(w(z)<n\). One can replace the
exponent two by any fixed integer greater than one.

**Consequence.** If M is subexponential and \(H'\) grows
exponentially along a subsequence, for any fixed h and m there
are products satisfying (4) there with L exponential and
\(Q\le L^{1/16}\). Hence bounding the lengths of only those
products by \(2^{o(n)}\) for one fixed h and m suffices for
subexponential merge counting given the M bound. In fact one
can require the right strip of v to have **no repeated rows**
from the first through the last chosen output, including every
intervening tick.

Choose v realizing \(H'\). Its first \(H'\) leaves see distinct
right rows by invertibility. Take any interval of
\(\lfloor\sqrt{H'}\rfloor\) leaves inside those and apply the
preceding window assertion. The highest vertex z of the product
is wholly within that interval, so it is a strict descendant and
\(l_z^2\le H'\). The length and period bounds follow since
\(L\ge\sqrt T\). The same proof works with a single piece in
place of the full right strip if one uses the H statistic of the
piece bound. Condition (4) alone need not put a given occurrence
in the first \(H'\) leaves. The search uses the weaker condition.

For comparison, if the only restriction on the top is
\(w(z)<n\), then under subexponential M the absence of long
products already bounds p. Apply the first theorem with one more
group and drop the last group, keeping its choice fixed. Its
predecessor is a proper top.

## The cost of the merge counter from just a pair

For \(h=1,\ m=2\) take just two copies of x inside z with
the additional requirement (4). It is enough for each strip
period separately to fit inside \(l_x\). Let B be the largest
such \(l_x\), taking one if there is no pair. Then
\[
                \log J\le 4\log B+
                      O\big(\sqrt{n\log(nM)}\big).             \tag{5}
\]
Thus bounds on M and B suffice for subexponential work from
n alone. No test on the number of copies of a given pair
is needed. The obstruction in (5) can be restricted further
to \(w(z)-w(x)\le(\log_2 l_x)/64\), in which case the period
tests are automatic by (2).

Indeed take a vertex with \(H_v=H'\) and an interval of
\(\lfloor\sqrt{H'}\rfloor\) leaves there. The cases without
nonleaves or with \(H'=1\) follow directly from the piece bound.
Take a whole vertex of span \(T\ge
\lfloor\sqrt{H'}\rfloor/((2n+1)M)\) in this interval.
Either \(\log T=O(\sqrt{n\log(nM)})\), or the construction
in (3) with \(S=\log T\) finds two copies of span
\(l_x\ge\sqrt T\) and a top z of span at most T. This forces
(4) and \(B\ge\sqrt T\). The rank difference is at most
\(W_1=S/128\). Both cases give (5) after substituting
in the bound on J. This is a counting argument, so the search
for the pair is not part of the algorithm.

There is an equivalent test if one wants a converse too. In
(4) replace \(H_v\) by the maximum of one and \(J(C)/n^2\)
over single [right pieces](rank-gap-tapes.md) C at v.
Here \(J(C)\) counts distinct endpoints with complete witnesses
inside C. This replacement can only decrease the score.
It still bounds J after multiplying the maximum score by
\(\operatorname{poly}(n)M\), by the same piece bound. Hence
(5) still holds with the new B. Now \(B\le\sqrt J\) since
every local witness is valid globally. As \(M\le(n-1)J\), the
two new growth requirements together are equivalent to
subexponential J.

## Testing squares and cubes

Use the [Python check](rank_gap_products.py) or the
[single-pass scanner](rank_gap_products.cpp). For each pair
\((x,z)\) keep the paths with strip period at most \(l_x\),
counting the pair only when at least two paths survive. The
period is the least common multiple of the right-piece periods
encountered on the path from x to z, excluding x. The Python
code works from a [two-pass layout](rank_gap_tapes.py). The
native code saves the whole row on the first leaf entering a
queue. When that queue drains, its newly exposed strip can be
advanced in isolation from that row up to the leaf count. A
return in this time gives exactly the same period as testing the
pieces. In particular a return at the time limit itself is valid.

For two surviving pairs \((x,u),(u,z)\) choose two paths from
each. Require their four strip periods to divide a common Q
at most \(l_x\). Also require the lower two offsets to differ
by a multiple of **both** upper periods. Count this triple
of vertices once if some choices pass. This is the square
test above. To extend to a cube add a pair below it and require
the new offset difference to be a multiple of the periods of
all four preceding strips. All six periods must fit jointly
within the new bottom leaf length. These are sufficient tests,
with no search over arbitrary rectangles outside the graph.

The census uses no lower bound on L and allows \(Q\le L\).
In particular its positive examples need not satisfy the much
stronger asymptotic scale separation. The optional repetition
threshold r changes the fit to \(rQ\le L\). The tests can
take at least the full period to construct the graph and may
visit many paths. They play no role in the cost of the merge
counter.

With `--witness` the scanner reports the total chains of two
and three qualifying pairs, even before checking congruences.
For a positive square it also gives one maximizing \(L/Q\),
including the widths and starts. The `--exterior` columns count
squares at proper tops and the subset satisfying (4). In this
mode it also counts pairs at proper tops, the subset satisfying
(4), and the maximum bottom span in this subset, reporting zero
when empty. The pair counts do not require a common period.
Save even the child lists of vertices with no return in
their span. In descending vertex order send to every child
the maximum of the parent's own \(H_v\) and the score arriving
from its ancestors. This gives exactly the maximum over strict
ancestors at each vertex. The [native tests](test_rank_gap_products_native.py)
compare the scanner with the two-pass implementation. The
[Python tests](rank_gap_products_tests.py) also compare path
periods with isolated sweeps and replay a positive square
through the occupancy gates.

    g++ -O3 -std=c++17 rank_gap_products.cpp -o /tmp/products
    /tmp/products --witness --cube --exterior 31 54 58 66 69
    python3 -m unittest rank_gap_products_tests test_rank_gap_products_native

## Packed examples

At width 54 the four windows start at
\[
                2352970+1888i+485344j,\qquad i,j\in\{0,1\}.
\]
Each has 428 outputs. The prefix through rank 30 agrees on
all four. Ranks 31 through 42 depend only on i, and ranks 43
through 54 only on j. Both strips have period dividing 16.
At width 58 the corresponding starts are
\[
                670336+94440i+821316j .
\]
Here \(L=511, Q=24\), and the three widths are 34, 44 and 58.
Both examples were replayed directly with the occupancy sweep.
For instance from the project directory one can run

    from rank_gap_products import replay
    assert replay(54, (30, 42, 54), (2352970, 2354858, 2838314, 2840202), 428, 16)
    assert replay(58, (34, 44, 58), (670336, 764776, 1491652, 1586092), 511, 24)

## Measurements with the right strip included

The following runs with repetition threshold one span 328,769,306
ordinary outputs. Each pair of vertex types is counted once per
width. A proper top z has \(w(z)<n\). Squares count triples of
vertex types with aligned alternatives on each of their two
segments.

| n | Pairs | Proper top | Squares |
|---:|---:|---:|---:|
| 31 | 57 | 35 | 0 |
| 47 | 516 | 482 | 0 |
| 50 | 16 | 10 | 0 |
| 51 | 723 | 717 | 0 |
| 54 | 1342 | 836 | 6 |
| 56 | 302 | 18 | 0 |
| 58 | 3931 | 1623 | 16 |
| 60 | 1033 | 889 | 0 |
| 62 | 1469 | 511 | 0 |
| 64 | 3551 | 2102 | 0 |
| 66 | 8404 | 4736 | 2 |
| 68 | 1558 | 1392 | 0 |
| 69 | 332 | 326 | 0 |
| 70 | 12596 | 2164 | 0 |
| 72 | 866 | 482 | 0 |
| 74 | 1397 | 756 | 0 |
| 80 | 3872 | 2234 | 0 |
| Total | 41965 | 19313 | 24 |

All 24 squares used a full-width top. No synchronized cube
occurred. **None of the 19,313 pairs at proper tops passed
(4)**, hence B was one throughout. The test allowed all
rank differences. These are finite observations. No general
exclusion or subexponential upper bound on B or M follows.

    /tmp/products --witness --cube --exterior 31 47 50 51 54 56 58 60 62 64 66 68 69 70 72 74 80
