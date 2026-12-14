# Counting by the temporal separation of two independent mask choices

Use two binary readings X and Y on a common period P. Write E
for cyclic factor score, the largest distinct k-factor count
divided by k. Set
\[
           F=\max(E(X),E(Y)),\quad D=E(X,Y),\quad
           L=1+\lceil\log_2 P\rceil.
\]
Partition the P starting ticks arbitrarily into C classes.

For a positive lag d let \(H_{XY}(d)\) be the largest \(j+1\)
for which four starts **in one class** have

* the same X on \([0,j+d)\) and the same Y on \([0,j)\),
* all four possibilities for \((X(j+d),Y(j))\).

Use zero if there is no such j. Include \(j=0\). Compute
\(H_{YX}\) with the readings exchanged. Take
\[
 W=\max\left(1,\ \max_{H\in\{H_{XY},H_{YX}\},\,a=1,2,4,\ldots}
         \frac1a\sum_{d=a}^{2a-1}\min(a,H(d))\right).
\]
There are no tests at \(d\ge P\). This statistic uses only
**one duration per lag**, discarding the number, words and
locations of the witnesses. Even a very long ambiguity at one
lag in every dyadic band costs at most one.

**Theorem.** For every such partition,
\[
        D\le O(C F^3 L W),\qquad W\le 3D L .                  \tag{1}
\]
The two-sided extension ranks from the
[section criterion](rank-section-cycles.md#a-bound-for-arbitrary-collections-of-periodic-words)
also admit a linear bound in factor score up to logarithms,
proved [below](#a-linear-bound-for-the-two-sided-ranks).

## Consequences for packed counting

Take \(X=M_i,\ Y=M_{i+1}\) on inverse ticks, with
\(M_i=[x_{i-1}>0][x_i>0]\). At each site one can instead use
\(Y(t)=M_{i+1}(-t)\) by the
[opposite-direction theorem](rank-clock-opposite.md).
The [two-edge algorithm](rank-local-pairs.md) then counts in
deterministic bit work polynomial in n, the largest **individual**
mask score, and the largest \(CW\) among the selected pairs.
Here \(P<4^n\). The partition can vary per site. The algorithm
needs neither the classes nor the lag measurements as inputs.
For instance require the four starts to have identical piles
on any prescribed \(b=o(n)\) sites. This costs
\(C\le\binom{n+b}b=\exp(o(n))\). One may include a constant
number of prescribed time offsets for these piles too.

At ordinary adjacent masks only a restricted set of witnesses
needs testing. When \(X=M_i\) is the later choice and \(d\ge2\),
it must have \(X(j)=0\), since a hit at j gives
\(X(j+1)=Y(j)\) and both X bits are fixed. When \(M_i\)
is the earlier choice and \(j>0\), it must be zero at \(j-1\)
by the same identity. These restrictions use the inverse rule
at a positive left and center site.

In particular if the single-mask scores are subexponential but
the neighboring score is exponential, at some site **every**
partition into subexponentially many classes must admit
exponentially many distinct lags with exponentially long
four-way agreement before the earlier choice. Indeed, if the
average defining W reaches \(2^{cn}\), at least \(2^{cn}/2\)
lags have \(H(d)\ge 2^{cn}/2\), since each contributes at most
a to the sum. The witnesses can even be required to lie in
a **single common class** across those lags, losing at most C
in the number of lags. The growth of these quantities remains
open.

## The extension graph at two different lengths

Work first in a fixed class, counting only starts in it. Put
\(N(i,j)\) equal to the number of distinct pairs of prefixes of
length i in X and j in Y. For each such pair draw a bipartite
graph between the possible next X letters and the possible
next Y letters, joining precisely the combinations realized.
Let \(R(i,j)\) sum the cycle ranks, counting only incident
vertices. For bits each graph contributes one exactly for all
four edges, and zero otherwise.

Counting edges, vertices and components gives
\[
 N(i+1,j+1)-N(i+1,j)-N(i,j+1)+N(i,j)\le R(i,j).
\]
The two negative terms count the two sets of vertices. Sum
over the square \(0\le i,j<k\) to obtain
\[
 N(k,k)\le N(k,0)+N(0,k)-1+\sum_{i,j<k}R(i,j).               \tag{2}
\]
This handles arbitrarily many single-sided branches for the
cost of the two individual factor counts.

Write \(B_X(i)\) for the increase in the **unrestricted**
X-factor count from i to \(i+1\), starting with one empty word.
Every rectangle uses a special X prefix and a special Y prefix,
so \(R(i,j)\le B_X(i)B_Y(j)\). The
[periodic branching estimate](rank-block-breaks.md#how-many-words-can-branch-at-a-given-length)
gives \(B_X(i)\le18F^2\) at each i. On a diagonal
\(i=j+d,\ d>0\), one has \(j<\min(H_{XY}(d),k-d)\) whenever
a rectangle occurs. Summing \(B_Y(j)\) over this initial range
bounds that diagonal by
\[
                   18 F^3\min(H_{XY}(d),k-d).
\]
The main diagonal costs at most \(18F^3k\), and the opposite
diagonals use \(H_{YX}\). In a dyadic band starting at \(a<k\),
\(\min(H,k)\le(k/a)\min(H,a)\). Hence each band costs at
most \(18F^3kW\) per direction. It suffices to take \(k\le P\)
since longer words have no more choices. Sum (2) over the
classes and divide by k to prove the upper bound on D.

## Charging only one tree

For arbitrary alphabets the ranks satisfy
\[
                  \sum_{i,j<k} R(i,j)\le N(k,k)L.              \tag{3}
\]
Give each distinct joint k-word weight one. In the prefix
tree of the X projections choose at each node a heaviest
child by total descendant weight, including multiplicities
of the X words.

Fix an X prefix u. At every graph for u and a Y prefix v,
keep all edges at the chosen child and one incident edge at
each other left vertex. This is a forest since at most one
left vertex has degree greater than one. Thus charge at most
degree minus one at each unchosen child a. As v ranges over
**all depths below k**, these charges at a sum to the number
of distinct Y words of length k paired with \(ua\), minus one.
Indeed the degrees are exactly the child counts in the tree
of these Y words. The sum is bounded by the weight of \(ua\).

Now sum over u. Each joint k-word pays only for steps to
unchosen children in the X tree. Each such step at least
halves the available weight, so there are at most L along
its path. This proves (3).

For the second inequality of (1) discard the class restriction,
which can only increase every H. An unrestricted witness at j
also gives one at every smaller nonnegative j by moving the
starts forward together. For \(a\le d<2a\) each of the
\(\min(H_{XY}(d),a)\) resulting depths gives a different
positive entry of the rank table for \(k=3a\).
Apply (3) and \(N(k,k)\le kD\), then exchange X and Y.

## A linear bound for the two-sided ranks

For any finite collection of periodic words with periods at
most P let N now count pooled cyclic factors, and write
\(E=\max_k N(k)/k\). Let \(R_j\) sum the ordinary two-sided
extension ranks over all cores of length j. Thus a core z has
an edge \((a,b)\) when \(azb\) occurs. Then
\[
                    \sum_j R_j=O(E L^2).                       \tag{4}
\]
Here one can assume at most P words in the collection, as
when pooling packed widths with \(P=4^n\). In general replace
L on the right by \(1+\lceil\log_2(P\cdot\#\text{words})\rceil\).

Take every seam in every word. Read to the left in reverse
order for X and to the right for Y. Only the finite list of
paired k-words is needed for (3), whose proof uses the log of
the number of samples in place of the period log. The leaf
count is \(N(2k)\). At depths i and j the two prefixes form
one contiguous core of length \(i+j\) with that split, so
the total rank there is exactly \(R_{i+j}\).
For dyadic a use \(k=2a\). Each length from a through
\(2a-1\) contributes at least a times to (3). The rank sum
in the band is therefore \(O(E L)\). The empty core costs
at most \(N(2)\), and a core of length at least \(P^2\)
has unique extensions by the common product period of any
two source words. Summing the bands proves (4).

In particular for the section words pooled through width n,
the number of new cycle closures summed over widths is
\(O(n^3 G_n)\), improving the previous \(O(n^3G_n^2)\).
Indeed use \(P=4^n\) and bound the pooled cyclic score by
the sum of the individual cyclic scores, at most
\(n(G_n+1)\) for the largest nonwrapping score \(G_n\).

The [literal tests](test_rank_mask_lags.py) check the square
bound, the charges and lag monotonicity on all pairs of binary
words of length five and test the full product of two pulse
periods. The [full-period measurement](rank_mask_lags.py)
uses bitsets of starts and pairs only actual binary branches.
There are fewer than P branches per tree after unary steps
are discarded. At width 24 for \(M_{12},M_{13}\) without
classes, it counts 209 complete rectangles summed over all
prefix lengths, with \(W=4.5\). This is a measurement on
the supplied lap, outside the period counter.
