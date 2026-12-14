# Repeated whole excursions and their spacing on a chosen set of outputs

The [repeated prefixes](rank-gap-ladder.md) needed under the
small-graph hypothesis have a further constraint. **They must recur
often enough to account for the logarithmic growth in length.**
This applies even to a sparse set of outputs, if length throughout
the test counts just those outputs.

Write M for the size of the [productive graph](rank-gap-root.md),
p for the packed period. Use ordinary outputs 1 through p, with
no wrapping. Select any nonempty set A of outputs, called marks.
In particular one can select

* all outputs,
* a consecutive interval of outputs, or
* disjoint fresh factor starts at one site, even inside a single
  gap on whose opposite side we want to measure repetition.

Here and below mark counts refer to actual occurrences. Identical
prefixes can have very different numbers of marks. All logarithms
are binary.

## Statement

Suppose \(m=|A|\ge2^{\epsilon n}\) and \(\log M=o(n)\).
Fix \(0<\theta<1\). Choose any integer sequence d satisfying
\[
             \log(2+M/n)=o(d),\qquad d=o(n).
\]
There are positive constants \(\gamma,\rho,C\) depending only
on \(\epsilon,\theta\). All but \(o(m)\) marked outputs t
have the following property.

There are at least \(\gamma n/d\) **disjoint rank intervals**
\((a,b]\), each of width between \(\rho d\) and d. For each
of them there are the following intervals of outputs.

* An enclosing interval Z containing t. Cut b stays free on Z
  if present, and the rows through b are distinct there.
* At least \(2^{2\gamma d}\) disjoint copies X of a common
  prefix history through rank a, inside Z. One copy contains t.
  The prefix rows are all distinct within a copy. Each copy
  carries between H and \(2H\) marks, with
  \(H\ge m^{1-\theta}\). Together the copies carry at least
  \(2^{-o(d)}\) of the marks of Z.
* Each X sits at the same offset inside a different **whole**
  free excursion at cut a. Both contacts flanking that excursion
  lie in Z. These excursions have identical histories through
  rank a and the same stationary position of rank \(a+1\).
  The particles in \((a,b]\) have pairwise distinct histories
  across the excursions, differing at every aligned tick.
  These strips use a common interval of at most Cd sites and
  have isolated periods at most \(4^d\), allowed to vary.
* From t, for **every** \(1\le h\le2^{\gamma d}\), take the
  h preceding and h following copies. The interval from the
  start of the earliest of these copies through the end of the
  latest contains at most \(h H 2^{o(d)}\) marks. In ordinary
  time its length is at most \(h |X|2^{Cd}\).

Moving to higher selected rank intervals, the enclosing interval
of the lower one lies inside the copy containing t for the higher
one. The site intervals of the strips are disjoint too.

When A consists of all outputs, take H equal to the exact copy
length. In particular h complete excursions on either side are
available within \(h |X| 2^{o(d)}\) outputs measured between
corresponding positions. The enclosing interval has length
at most \(2^{o(d)}\) times the sum of the copy lengths. This
conclusion also holds for a consecutive interval A if the
enclosing intervals Z are required to lie in A, by the
restriction below.

Thus merely having exponentially many different strip phases on
a long wait would not suffice. The packed history would have to
**return through the same complete excursion** many times within
these spacing bounds. We have no proof excluding this behavior.

## A finite bound on the cost of sparse copies

Use the ordered [forest of occurrences](rank-gap-leaves.md).
We may take all sinks as roots. We may also work below one
occurrence of a vertex v, taking its children as roots and
restricting A to its leaf interval. For a nontrivial set of
marks this requires that v be a nonleaf. In this case all
ranks used are at most the cut of v.

A third option, for A inside any interval I of outputs, is to use
the maximal whole vertex occurrences inside I. As in the
[window estimate](rank-gap-ladder.md#a-pair-without-an-exterior-requirement)
these are at most \((2n+1)M\) roots covering I. This can be
combined with the restriction to children of v by using I inside
the leaf interval of v. Take a root index of cost at most
\(\log U\) bits, where U counts available roots.

Let \(m(V)\) be the number of marks in an occurrence V and
\(|V|\) its span in outputs. Discard occurrences with zero marks.
The remaining forest partitions all marks at each branch.

Use \(B=\lceil n/d\rceil\) bins of d consecutive widths.
On the path of a mark in each visited bin let Z be its highest
occurrence and X its lowest, of widths b and a respectively.
For fixed Z the possible X occurrences partition the marks of Z.
Indeed all children of a vertex have the same width, namely its
cut. Whether an occurrence X ends its bin going downward is
known without choosing a child.

Group those X occurrences in Z by

1. the productive type x of X,
2. the position q of rank \(a+1\) on X, using n if \(a=n\),
3. \(\lfloor\log m(X)\rfloor\).

The position is fixed because cut a is free on X. Denote by
\(k_i\) the size of the group containing the chosen X in bin i
and by \(S_i\) its total mark count. For empty bins set \(k_i=1\).
For a marked output t define its loss D(t) by adding these
nonnegative terms along the descending path.

* Charge \(\log(m/m(Z))\) for the first Z.
* Within each visited bin charge \(s_i=\log(m(Z)/S_i)\).
* Between bins charge \(\log(m(X)/m(Z'))\) where \(Z'\)
  is the next top after X.

These definitions leave the multiplicity within a group uncharged.
Since the final X is a leaf of mass one, telescoping gives
\[
 \left|\log m-D(t)-\sum_i\log k_i\right|\le B.                 \tag{1}
\]
Indeed \(S_i/m(X)\) is between \(k_i/2\) and \(2k_i\).

**Finite estimate.** Put
\[
 R=(1+M/B)^{2B},\qquad
 G= U R\binom{n+B}B\binom{2n+B}B .
\]
Then
\[
   \sum_{t\in A}\frac1{\prod_i k_i(t)}\le G,\qquad
   \frac{\#\{t\in A:D(t)>u\}}{m}\le G\,2^{B-u}.               \tag{2}
\]
In particular a uniform positive loss per bit of multiplicity
cannot persist. If every t satisfies
\(D(t)\ge\delta\sum_i\log k_i(t)\) with \(\delta>0\), (1)
and (2) give
\[
                \log m\le (1+1/\delta)(\log G+B)+B .
\]
The same bound with \(\log G\) replaced by \(\log(G/f)\)
works if this holds on a fraction f of the marks.

To prove (2), record the root index and the first and last
type in every visited bin, including empty markers. There are
at most R endpoint records by the
[bin estimate](rank-gap-ladder.md#a-pair-without-an-exterior-requirement).
In order of increasing bin, q is nondecreasing. All positions are
readable on the output t itself. Likewise
\(\lfloor\log m(X)\rfloor\) is nondecreasing by nesting and
at most \(2n\) since \(p<4^n\). Thus the number of complete
records is at most G.

Fix a record. Starting at the specified root, the specified
group in the first Z is known. Choose one member uniformly.
Going to the next top is then forced by its type, since sibling
types are distinct. Continue down the bins, failing on any
inconsistency. Each t with this record is reached with
probability exactly \(1/\prod_i k_i(t)\). This proves the
first inequality, and (1) gives the second. These probabilities
are only a counting argument, with no sampling assumption on A.

## Retaining enough ranks and enough marks

Now \(\log G+B=o(n)\), since \(\log U=o(n)\) and
\(\log(1+M/B)=O(\log(2+M/n)+\log(d+1))\).
By (2), outside \(o(m)\) marked outputs,
\[
                 D(t)\le g=\log G+B+\sqrt n=o(n).
\]
Work along such a path. Write \(e_i\) for the number of sites
from q up to, but excluding, the position of rank \(b+1\)
on Z, using n at the outer edge. These half-open intervals are
disjoint along the path and \(\sum e_i\le n\). For all group
members, the right endpoint is shared by being inside Z.

If \(a<b\), every group member has a distinct sorted row of
the strip \((a,b]\) at any one fixed offset of its X. Indeed
the rows through b are distinct on Z, whereas the first a
positions agree on all X by type. Those two facts follow from
[distinctness on leaf intervals](rank-gap-products.md#copies-at-offsets).
Writing \(r_i=b-a\), we have the bounds
\[
           k_i\le \binom{e_i+r_i}{r_i}
                \le \binom{n+d}{d}=2^{o(n)}.                 \tag{3}
\]
For \(a=b\) there is just one member, also covered by (3).

Descend to the first bin whose bottom X has
\(m(X)<2m^{1-\theta}\). If the crossing happens on an edge
between bins, we still stop at the next bottom. Include that
bin for the moment. The accumulated log mass drop is at least
\(\theta\log m-1\). Applying the telescoping in (1) to this
initial segment and then dropping the last bin by (3) leaves
\[
           \sum \log k_i\ \ge\ \theta\epsilon n-o(n).
\]
Every retained X and every other member of its group carries at
least \(m^{1-\theta}\) marks, including after rounding down to
the lower endpoint H of its dyadic range.

Discard the following bins.

* Those with \(e_i>C_0 d\) or \(r_i<\rho d\).
  The discarded rank mass is at most \(n/C_0+2\rho n\).
  Concatenating the sorted lists at fixed, disjoint sites
  as in (3) bounds the sum of their log multiplicities by
  \(\log\binom{n+R'}{R'}\), with \(R'\) the discarded mass.
  This can be made less than \(\theta\epsilon n/8\) by choosing
  \(C_0\) large and \(\rho\) small.
* Those with \(s_i>d\sqrt{g/n}\). There are at most
  \(\sqrt{ng}/d=o(n/d)\) of these. Each remaining bin after
  the first deletion has \(\log k_i\le(C_0+1)d\).
* Those with \(\log(|Z|/|X|)>C_1 d\). By nesting their
  number is at most \(2n/(C_1d)\), since \(p<4^n\).
  Taking \(C_1\) sufficiently large limits this loss to
  \(\theta\epsilon n/8\).
* Those with \(\log k_i<3\gamma d\), costing at most
  \(6\gamma n\) in all.

For small enough fixed \(\gamma\), at least \(2\gamma n/d\)
bins remain. In each, \(S_i\ge m(Z)2^{-o(d)}\), with
\(2^{3\gamma d}\le k_i\le2^{(C_0+1)d}\).

## Whole excursions and nearby returns

Fix a remaining bin. In each member X, rank \(a+1\)
stays at q, and the last position in the prefix stays
below \(q-1\). Extend to the maximal free interval at a.
By the [excursion identity](rank-prefix-excursions.md#why-entire-lists-can-be-erased)
this is the entire autonomous prefix excursion below \(q-1\).
Sharing a single prefix row at the same threshold identifies
the entire list, without repetitions. The members X therefore
use disjoint excursions and have equal offsets within them.
At most the first and last can have a flanking contact outside
Z. Omit those two members, whether necessary or not.
This retains at least half the group marks for large d.

Both exteriors of each strip stay free throughout the retained
excursions. The strip histories are distinct at every aligned
output, by the same prefix argument as in (3). The excursion
length is at least \(m^{1-\theta}>4^d\), so the isolated
period bound \(4^{r_i}\) applies throughout, by the
[strip argument](rank-gap-products.md#copies-at-offsets).

It remains to ensure that the mark t itself belongs to one
of the retained members with enough nearby returns. The
following counting step works in each bin across the entire
forest. Use it for **all** groups with
\[
           2^{3\gamma d}\le k=k_i\le2^{(C_0+1)d},
\]
before any path-dependent deletions. The Z occurrences at the
tops of one bin are disjoint, and the groups partition their
marks.

Order the k members chronologically. For each dyadic
\(h=1,2,4,\ldots\) up to \(2^{\lceil\gamma d\rceil}\),
inspect the interval from the beginning of member \(j-h\)
to the end of member \(j+h\) for every center index j.
Reject a center if it uses an index outside \(2,\ldots,k-1\)
or if either count on this interval exceeds
\[
        d^4(2h+1)|Z|/k\quad\text{outputs},\qquad
        d^4(2h+1)m(Z)/k\quad\text{marks}.
\]
Each output of Z occurs in at most \(2h+1\) such intervals.
Thus the fraction of rejected indices for one h is at most
\((2h+2)/k+2/d^4\). Over all these h this is \(o(1)\).
Within one group each member carries at most twice the
marks of any other. The same \(o(1)\) bound therefore holds
for the fraction of rejected marks, uniformly in the groups.

Summing over bins, the total number of rejected pairs of a
mark and a bin is \(o(mn/d)\). Outside another \(o(m)\)
marks, fewer than \(\gamma n/d\) bins reject the center.
Use the remaining bins. Rounding h up to a power of two costs
a constant. Since \(m(Z)/k\le2H\,2^{s_i}\) and \(s_i=o(d)\),
the claimed bound in marks follows. The bound in elapsed
time follows from \(|Z|/|X|\le2^{C_1d}\), increasing C.
When all leaves are marked the two measures coincide, and
\(|Z|=k |X|2^{s_i}\). This proves the statement.

## A test using a site beyond all the selected strips

Apply this to the two-mask word
\(W_j=(M_j,M_{j+1})\) and its factor ratio F in the
[fresh-factor test](rank-strip-entropy.md#a-counting-test-strictly-to-the-left-of-the-observed-site).
Under \(\log M=o(n)\), exponential F forces some nonleaf
vertex occurrence v and a fixed site j in its right strip
with exponentially many disjoint fresh factors inside its
leaf interval. The lengths can be taken equal. Indeed the
terminal-word argument there loses only \(O(M)\) in passing
from F to a count at one terminal.

Mark their starts and take the children of v as roots.
All selected strips are then on the **left** of the
fixed free cut of v, with all the fresh factors on the
right. Each retained copy X contains at least \(H-1\)
**whole** fresh factors, since at most one disjoint
factor starting there can cross its right endpoint.
All copies are witnessed at one site and one length.
Freshness here compares against the whole lap at that
site. It is not required that the varying strips themselves
produce fresh words.

Consequently, a fixed positive lower bound on D per bit
of multiplicity on even a \(2^{-o(n)}\) fraction of these
marked paths, uniformly in the candidate terminals and
marks, would force subexponential F under the same M
hypothesis by (2). Alternatively it would suffice to
exclude the stated returns with densely spaced fresh marks
for some allowed d. The [pair counter](rank-local-pairs.md)
would then have subexponential work from n alone. The tests
are necessary properties of a failure of that bound.
The growth estimates remain open.

## Finite checks

The [audit](rank_strip_density.py) uses a literal lap and
computes the success probability of every attained record in
(2) as an exact fraction. The [checks](test_rank_strip_density.py)
verify the probability bound, (1) and coverage of the marked
set for all bin widths through n equal to 15. They use all
nonempty subsets through n equal to four, then three selections
per width.

For example, at width 29 and d equal to 15 take Z beginning at
output 2804 of span 5678. One group with \(a=16,\ b=29,\ q=16\)
has twelve copies of length 17 beginning at

    2858 3325 3800 4270 4742 5209 5677 6144 6616 7086 7561 8028

Each copy starts 14 ticks into the same 435-output prefix
excursion. At **every** aligned tick of those excursions, the
twelve right strips differ. With all outputs marked, these
copies cover 204 of the 5678 marks of Z. If marks occur just
on outputs congruent to one modulo three, they still form one
group and cover 69 of 1892 marks. Each copy then carries five
or six marks. This checks the finite grouping and excursions,
without asserting the asymptotic estimates at these parameters.

    uv run --locked pytest -q test_rank_strip_density.py
