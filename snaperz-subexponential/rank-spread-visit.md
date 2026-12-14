# Independent visits at both ends of a fixed time delay

If individual sites produce exponentially many new words,
one can prescribe local choices **independently at both ends**
of a single long delay. The choices use the same sites and
pile sizes in exponentially many disjoint time intervals.
Between the two samples the particles must repeatedly move
in both directions across a whole strip, including all the
chosen sites. The strip boundaries and a neighborhood of the
observation itself can be frozen at both sampling times.

This strengthens the spatial requirement on single rows in
[the independent choices test](rank-gap-density.md) in the
time direction. We only ask for two different pile sizes at
a chosen site, without the staggered section requirement there.

## Statement

Take ordinary outputs 1 through p of the packed lap, numbered
from one, and sites from zero. Use the same factor ratio B
of the two collision bits as in the
[tree bound](rank-spread-tree.md). A fresh word is nonconstant
and appears here for the first time across all sites, breaking
ties by site.

Suppose \(B\ge 2^{\epsilon n}\) on a subsequence. There is a
constant \(c>0\) such that at each sufficiently large such n
the following objects exist, writing \(m=\lfloor cn\rfloor\).

* A site j, a delay \(H\ge 2^m\) and at least \(2^m\)
  disjoint intervals of outputs. Each interval contains many
  samples \([t,t+H]\), possibly overlapping inside the interval.
  At j the word on each sample is fresh. All selected t agree
  modulo \(2^m\lfloor\sqrt n\rfloor!\).
* A common range of ranks, with free exterior cuts throughout
  each interval. In each interval these ranks use exactly the
  same range of sites \([s,r]\) containing j, with empty
  exterior sites. There is a fixed \(s<y\le r\).
* After trimming a fixed small fraction of the delay from
  each end of every sample, there are at least
  \(2^m\) disjoint rounds of transport. In each round, across
  every edge between s and y some positive mass goes right
  and some goes left, on separate steps. These events can
  even be required in sequence, first the rightward ones in
  order from s to y and then the leftward ones in reverse.
  In each round the first \(y-s+1\) of the common ranks
  also have contact at every internal cut.
* On the whole family of samples the row at t is fixed on
  the sites of \([s,r]\) within distance m of s, y, r or j.
  The same holds at \(t+H\), with its own fixed data.
* Choose two disjoint sets of m sites each in the unfrozen
  part of \([s+m,y-m]\). At each site specify two different
  nonnegative pile sizes. Every binary assignment on the first
  set at t together with **any** assignment on the second at
  \(t+H\) occurs for at least \(2^m\) different t in **every**
  interval. Each set can use just one pair of sizes throughout,
  even across the intervals.

The frozen strips also give identical histories on their
interiors for the preceding \(\lfloor m/4\rfloor\) steps,
losing one site from each side per step by the
[inverse update](local-history.md#1-enough-local-information).
The choices need only exist. They are found below in the
actual orbit, with no change made to its dynamics.

Conversely the fresh words at the starts give an exponential
ratio if there are exponentially many disjoint intervals as
above. Pick one sample per interval. Extend its fresh word to length
\(2(H+1)\) using \(0,\ldots,H\) positions on its left.
The extensions are all fresh. Disjoint samples give distinct
starts and only a bounded number of samples are too close to
the lap ends. Thus excluding this pattern for each positive c
would suffice for the [counter](rank-local-pairs.md). Its
exclusion remains open.

## Finding intervals of comparable length

Use the [two maximizations](rank-spread-pairs.md#two-maximizations-in-one-enclosing-interval).
Here are the parameters for the proof. All logarithms are to
base two. Choose a fixed integer \(q>16/\epsilon\). Fix j and
a dyadic length \(k\ge2\) giving at least \(2^{3\epsilon n/4} k\)
fresh words at j. As in the tree proof one can round a maximizing
length up to the next power of two, losing fewer than k starts
at the end, then pigeonhole first occurrences by site.

For a time interval X let \(C(X)\) count such fresh k-words
wholly inside X. At positive counts use the component visiting
j formed by contacts in X. Put
\[
 S(X)= |X|2^{w(X)+l(X)}
\]
where the widths count its ranks and sites. Both widths are
monotone under inclusion. Maximize \(C/S^{1/q}\) on the lap
at I. Write \(T=|I|\), \(C=C(I)\). Then
\(C\ge 2^{\epsilon n/2} k\) since \(S\le 2^{4n}\).

Choose a small fixed \(\alpha>0\), to be decreased as needed,
and \(M=2^{\lfloor\alpha n\rfloor}\). Split I into M intervals
of count at least \(C/(2M)\) by dividing the ordered starts
evenly, losing fewer than k words at each cut. In each interval
maximize \(C/S^{1/(2q)}\) at X. Comparing X with its interval
and with I gives
\[
 C(X)\ge C/(2M)^2,\qquad
 C(Y)\le C(X)(|Y|/|X|)^{1/(2q)}\quad(Y\subseteq X).
\]
In fact \(C(X)/C\) lies between
\((2M)^{-1} z^{1/(2q)}\) and \(z^{1/q}\) for \(z=S(X)/S(I)\).
We may assume \(C(X)\ge 2^{\epsilon n/3}k\).

Here is a useful uniform estimate. For **every** \(Y\subseteq I\)
with \(C(Y)\ge C/M^4\), the total loss of the two widths is
at most \(4q\log M\), by comparison to I. The left rank
cannot move. Otherwise the new left cut stays free on Y
but meets in I, which the
[closing bound](rank-gap-descent.md#how-far-back-in-rank-the-parent-must-start)
forbids since \(|Y|\ge C/M^4>4^{4q\log M}\) for small enough
\(\alpha\). The leftmost particle stays fixed too. Thus all
these intervals retain the first \(w(I)-d\) ranks and the first
\(l(I)-d\) sites, where \(d=\lceil4q\log M\rceil\). Set
\(s\) to the leftmost site and \(y=s+l(I)-d-1\).
The site width of each X is at least a positive fraction of n
independent of small \(\alpha\). Indeed different fresh words
give distinct projected starting rows in X by isolated evolution.
On l sites there are at most \(\binom{n+l}{l}\) rows, with
logarithm \(o(n)\) if \(l=o(n)\).

## A common delay and repeated passages

Fix \(0<\rho<1/32\) small enough that
\((8\rho)^{1/(2q)}<1/4\). Pigeonhole the rank and site ranges
of X and the bin of \(L=|X|\) obtained by rounding down to
powers of \(1+\rho/10\). There are only polynomially many
choices. Keep at least \(2^{\alpha n/2}\) intervals X.
Use the name r for their common rightmost site.
With U the lower endpoint of the bin, set
\(H=\lfloor(1-2\rho)U\rfloor\).

Use every fresh start in the first \(\lfloor\rho L\rfloor\)
outputs of X. There are at least
\[
     \big(1-(1-\rho/2)^{1/(2q)}\big) C(X)-k
\]
such starts by applying the upper bound on subintervals
to the remainder. Each \([t,t+H]\) fits in X and contains
the original fresh k-word at its beginning. The projected rows
at the starts in each X are distinct. So are the projected
rows at the ends, by invertibility on the isolated ranks.
These projections are precisely the occupancies on \([s,r]\),
by [activation](carry-return-activation.md#the-particle-and-site-ranges).

Use the middle portion of X obtained by removing
\(\lceil 4\rho L\rceil\) outputs at both ends. This portion
lies inside **every sample** even after trimming
\(\lfloor\rho H\rfloor\) at each end. It contains at least \(C(X)/3\)
fresh words, using the subinterval bound on both removed parts
and losing at most \(2k\) at the seams. Divide the portion
into M consecutive intervals each with count at least
\(C(X)/(8M)\ge C/M^4\), by cutting on starts as before.
Thus each visits every site from s to y and sees contacts at
every cut internal to the retained ranks. These include the
first \(y-s+1\) ranks since \(w(I)\ge l(I)\).

Across an edge between successive sites in this strip there is
an inverse collision in every two consecutive intervals. Read
backwards. Once the right site is occupied, it cannot empty
without a collision, and the left site must be visited in the
next interval. At a collision the mass strictly left of the
edge increases by one in the next inverse step. Since this mass
lies between zero and n,
any \(2(n+1)\) intervals force a flux of the opposite sign
as well. Ordinary motion reverses both signs. Reserve one such
group and one extra interval per desired event in the indicated
order, for each round. The extra interval ensures the step
out of the last tested row stays inside the round.
At least \(M/O(n^2)\) rounds fit. This proves the passage
claim with a fixed small fraction trimmed from each sample end.

## Keeping choices independent

We give details since shattering the sets of starting and ending
rows separately would not ensure independent choices.

In each X there are at least \(2^{\epsilon n/4}\) samples.
Keep the largest class of t modulo \(2^m\lfloor\sqrt n\rfloor!\),
losing \(m+o(n)\) bits in the log size. Use c small compared
with \(\alpha\) and \(\epsilon\).
Hold the two rows fixed on the final sites beyond y and on
strips of radius \(\alpha n\) at s, y, r and j, rounding up and
intersecting with \([s,r]\). This uses \(O_q(\alpha n)\)
sites. There are at most \(\binom{n+b}b^2\) choices on b sites
over the two times. Keep the largest class separately in each
X. Decreasing \(\alpha\) makes the loss in log size smaller
than \(\epsilon n/32\). We do not yet need these values to
agree across intervals.

Use a constant alphabet by writing each pile as a quotient
and a remainder on division by a large fixed integer K.
Make both vectors of quotients constant within each X.
There are at most
\(\binom{n+\lfloor n/K\rfloor}n^2\) choices. Take K large
enough that at least \(2^{\epsilon n/8}\) samples remain per X.
The remaining start vectors of residues are all different, as
are the end vectors. We will use the following elementary fact.

**Fact.** A family of at least \(2^{a n}\) different vectors
of at most n letters from a fixed alphabet of size K realizes
all combinations of two designated letters at each of
\(\lfloor b n\rfloor\) positions, for some \(b=b(a,K)>0\).
Indeed if the maximum such size is h, the family has at most
\(\sum_{i\le h}\binom ni K^{2i}\) members by the
[shattering argument](rank-gap-density.md#extracting-independent-choices)
with complete graphs. This sum has sublinear logarithm at
\(h=o(n)\), and its log divided by n tends uniformly to zero
as \(h/n\to0\).

Apply the fact to starts. Keep just \(\lfloor b n\rfloor\)
of the resulting sites, taking b very small. We can insist on
exponentially many samples per combination. Before applying
the fact discard any sample in a class of size below
\(2^{\epsilon n/16}\) on **any** projection to at most
\(\lfloor bn\rfloor\) sites. At most
\(2^{\epsilon n/16}\sum_{i\le bn}\binom ni K^i\) are lost.
Use the fact with \(a=\epsilon/10\) and decrease b accordingly.

For each of the \(2^{\lfloor b n\rfloor}\) assignments take
all its original samples after the quotient step. Their end
vectors are still distinct. Give each a common value on
the selected start sites by keeping the largest class, losing
at most \(K^{bn}\) in size. Take b small enough that at least
\(2^{\epsilon n/24}\) remain. Repeat the preceding argument
on these end vectors outside the selected sites, with smaller
constants. Thus each assignment permits two-letter choices
at \(b'n\) end sites with exponential multiplicity for every
combination. Here and below round down the sizes.

Take \(b'>0\) so small that
\(\binom n{b'n} K^{2b'n}\le 2^{bn/4}\).
At least \(2^{bn/2}\) start assignments then share exactly
the same end sites and letter pairs. Use the fact once more
on this set of start assignments, retaining a positive linear
number of sites. Now every combination at the two times
occurs with exponential multiplicity in X. Fixed quotients
turn the designated letter pairs into actual pairs of sizes.

## Matching the intervals

At each time we have a list of at least \(\delta n\) sites for
a fixed \(\delta>0\). Order the two sizes at every site.
Their sum over both alternatives on the list is at most
\(2n\), since the assignments of all smaller and all larger
sizes each occur. On at least half the sites the larger size
is at most \(4/\delta\), so one common pair occurs at a positive
fraction of the sites.

Retain m such sites per time and only the four frozen strips
of radius m claimed in the statement. Giving the two lists of
chosen sites costs at most \(\binom n m^2\) possibilities.
Include the two pairs of sizes, the chosen time residue and
the two rows on the frozen strips. These strips use
at most \(8m+4\) sites. The combined log cost divided by n
tends to zero with c. Choose c small enough to spend less
than \(\alpha n/4\) bits and meet all the preceding exponential
and linear bounds. Pigeonholing now gives all the requested
agreements, including a common choice of the two assignments
available at each site.

The delay and intervals only occur in the necessary condition.
This proof does not give a procedure to find them without
reading the lap.

## Two samples per assignment at width 35

Here is a finite example with \(m=1\) and a weaker congruence.
Use both halves of the ordinary packed lap, splitting after
output 100830. Put \(s=0\) and \(j=y=r=34\), so the entire row
is in the common range. Take \(H=24000\). The following t give
the specified two occupancies, with times numbered from one.

| Site 8 at t | Site 12 at \(t+H\) | First half | Second half |
|---:|---:|---|---|
| 0 | 0 | 23027, 45067 | 129507, 138411 |
| 0 | 1 | 45571, 50619 | 125099, 156891 |
| 1 | 0 | 24067, 39603 | 124819, 131619 |
| 1 | 1 | 22995, 23307 | 129787, 154091 |

The first two and last two piles together are \((3,1,0,0)\)
at the starts and \((2,1,0,0)\) at the ends. Each sample has
two complete ordered rounds even after removing 100 steps at
each end. All starts agree modulo eight. This example does
not enforce the stronger modulus 240 in the theorem.
The [checker](rank-spread-visit.py) tests the two endpoint
rows, exact first occurrence against all sites and the passages
using prefix mass differences. Visiting every site in a round
ensures every rank contact by the activation rule.

    python3 rank-spread-visit.py
