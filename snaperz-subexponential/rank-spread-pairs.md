# Many covers inside one trajectory with a short periodic suffix

The [repeated pairs test](rank-rate.md) allows its pairs anywhere
in a packed lap. In fact one can require them all in **one isolated
trajectory**, with the same left end, covering all but a small
number of particles and physical sites at the right. Their lengths
and contributions of new words must also be large relative to the
enclosing interval. These restrictions can hold **at every scale in
one interval at once** if the support bound is exponential.

Use ordinary outputs 1 through p, and at each site j the word
\(W_j=(S,U,LS)\) of [three support bits](support-mirror.md).
Take B to be the maximum of one and the number of distinct
nonconstant length-k factors divided by k, over all sites and
lengths without wrap. The [counter](support-mirror.md#counting-from-support-words)
takes polynomial bit work in n and B from n alone. The following
is a bound for B. It does not prove its growth subexponential.

## The local test

Use the [first occurrences](rank-gap-phrases.md#phrases-pooled-across-sites)
of nonconstant length-k factors, comparing times then sites.
For fixed j and k let C on an interval count such occurrences
**wholly** inside that interval at j. In fact any fixed choice of
one representative of each word across sites works.

If C is positive then j is visited. Indeed, while j stays empty the
support immediately to its right persists. Join consecutive ranks
that meet at distance at most one somewhere on the interval. Use
the component visiting j, with rank range \((a,b]\), and the
interval \([s,r]\) of sites used by these ranks. These ranges
specify one another within the given time interval. Every site
in \([s,r]\) is visited and both exterior sites stay empty,
by [activation](carry-return-activation.md#the-particle-and-site-ranges).
Both exterior rank cuts stay free as well. On a subinterval
with positive count both ranges can only shrink. Write w for
the rank width and l for the site width.

Fix an integer \(1\le d\le n\). Choose one site, one dyadic
\(k\ge 2\), and one enclosing interval I of length T with
\[
                      T\ge8^d,\qquad C(I)\ge4^d k.
\]
Look for m disjoint subintervals J of I with these properties.

* Each J is covered by a left interval and a right interval
  overlapping on the same number h of outputs in every J, with
  \(0\le h\le\sqrt{k}\). Neither contains the other. Each
  exclusive part, omitting the overlap, has at least
  \(C(I)/2^d\) chosen words and at least \(T/2^d\) outputs.
* Both covering intervals in **all** pairs have the very same
  rank and site ranges. Thus each one sees every internal contact
  and visits every site in those ranges. The exclusive left parts
  must also have common ranges, and so must the exclusive right
  parts. These two smaller ranges may differ.
* Every one of these ranges, including those on exclusive parts,
  keeps the left endpoints a and s of I and loses at most d ranks
  and at most d sites on the right. The lengths of all exclusive
  left parts lie in one dyadic bin \([u,2u)\), and similarly on
  the right with its own bin.

Write \(H_d\) for the largest m, using at least one.
All counted words are distinct. Disjointness gives
\(m\le2^{d-1}\). More importantly,
\[
      \boxed{\displaystyle
      \log_2 B=O\!\left(d+\frac nd\log_2(2dH_d)\right).}       \tag{1}
\]
Thus a subexponential count follows if for **one** choice
\(d\to\infty,\ d=o(n)\) we have \(\log H_d=o(d)\).
Conversely if B is subexponential take such a d growing faster
than \(\log(2B)\). Then even the enclosing count threshold
fails. No choice of d or list of intervals is needed as input.

The particles omitted from I on each J evolve in isolation to
the right of the common range. They are confined to the last d
sites of I, with at most d particles. The same holds for each
exclusive part with its own range. Their motion therefore has
a repeating extension of period at most \(4^d\). Indeed the
finite sweep between empty exteriors is a permutation on fixed
mass, and there are at most \(\binom{2d}{d}\) possible rows
by stars and bars. If the strip is empty use period one. Every
piece contains at least one full period since \(T/2^d\ge4^d\).
In contrast, its observed prefix supplies at least \(2^d k\)
different words at a single site.

## A split covering all the same sites

Put \(S(X)=|X|2^{w(X)+l(X)}\) on intervals with positive count.
Consider a J such that for every subinterval X with positive count
and some integer \(q\ge1\),
\[
           C(X)/C(J)\le (S(X)/S(J))^{1/(2q)}.                 \tag{2}
\]
Set
\[
    \rho=2^{-1/(2q)},\qquad \beta=1-\rho,\qquad
    e=\lceil 2q\log_2(4/\beta)\rceil,\qquad h=4^e+2.
\]
Suppose \(k\ge h^2\) and \(C(J)\ge 8k/\beta\).
Then J splits as above with overlap exactly h, both covers
using the ranges of J and each exclusive part having at least
\(\beta C(J)/2\) chosen words.

To prove this, take the latest first visit F and earliest last
visit L among **sites** of J, numbering outputs from one.
A cover visiting all these sites has the rank range of J as
well by the activation rule. In particular any shorter contiguous
piece missing such a site has at most \(\rho C(J)\) words
by (2), since it loses at least one site if it has positive
count at all.

If \(F<L\), make an initial disjoint split after a tick u
in \([F,L-1]\). Choose u closest to the median chosen start
in J. Each cover has count at most \(\rho C(J)+1\). Indeed
splitting at the median gives at most \(C(J)/2+1\) on each
side. If moved right the left cover ends at F, and removing
its last output misses a site. If moved left the right cover
starts at L with the analogous property. Removing the opposite
cover and all starts crossing the split leaves at least
\(\beta C(J)-k\) on either side.

If \(F\ge L\), initially take covers ending at F and starting
at L. Each again has at most \(\rho C(J)+1\) words by
removing one output. Thus both exclusive parts have at least
\(\beta C(J)-k\) words, by excluding words contained in the
opposite cover and at most \(k-1\) starts crossing its inside
boundary. By (2) each exclusive part has lost at most e ranks
and e sites. Its length is greater than \(4^e\). Neither
left rank boundary can have changed. Otherwise the new left
cut stayed free throughout that part but met on the rest of J,
while the old left exterior stayed free. The [closing bound in
either direction](rank-gap-descent.md#how-far-back-in-rank-the-parent-must-start)
for a rank distance at most e forbids this. The leftmost
particle stays fixed, so the left site is unchanged too.

For \(F>L\), let x be a site last visited at L and y a site
first visited at F. Both belong to the last e sites of J, by
the losses on the two exclusive parts. On \((L,F)\) both are
empty. If \(x<y\), use the part after L. The sites strictly
between x and y contain at most e particles on \((L,F)\)
since the observed component there ends before x. The strip
evolves autonomously on these outputs. The first activation
of y at F is determined by the strip one step earlier. With
x still empty, the only way to activate empty y is an outgoing
push at its left. No strip row can repeat before this first
push, by determinism.

If \(y<x\), use the part before F and read backwards toward L.
The same strip estimate applies. In inverse time an empty x
receives the excess over one of its left pile, and y remains
empty at L. Thus the first reverse activation of x again
prevents a repetition. An empty strip cannot cause either
activation if the open time interval is nonempty. This gives
\[
                   F-L-1\le4^e
\]
by the same row count as above. The initial overlap in all
cases, including \(F=L\), is at most h.

Finally extend the left cover to the right until the overlap
is h. At most h starts are lost from the right exclusive part
and the left one is unchanged. The counts suffice to make the
extension possible and leave at least \(\beta C(J)/2\) words
on either side. Both covers still see all sites of J. This
proves the split.

## Two maximizations in one enclosing interval

Write \(K\) for the smallest power of two at least \(h^2\),
so \(\log_2 K=O(q\log(2q))\). Suppose
\[
       d\ge C_0 q\log_2(2q),\qquad
       B> K\big(1+n2^{4n/q+4d}\big)                         \tag{3}
\]
for a sufficiently large absolute constant \(C_0\). Extend
one occurrence of each distinct word at a maximizing length
to length k, the next power of two at least that length and
K. The length increases by a factor at most K and fewer than
k starts are lost. Each distinct extension contributes one
representative somewhere on the lap. Hence some site has
more than \(2^{4n/q+4d}k\) complete chosen occurrences.

At this site maximize \(C(I)/S(I)^{1/q}\) over intervals I.
Since \(S\le 2^{4n}\) by the Catalan bound on p,
\[
                 C=C(I)\ge2^{4d}k,\qquad T=|I|\ge C.
\]
Thus I qualifies as an enclosing interval. Put
\(M=2^{\lfloor d/(4q)\rfloor}\). Partition I into M blocks
each having at least \(C/(2M)\) complete chosen words.
For example divide the ordered starts as equally as possible,
cutting just before the first start of each later group.
At most \(k-1\) starts per group cross a cut.

**Within each block** maximize \(C(J)/S(J)^{1/(2q)}\).
Each such J satisfies (2). Write \(z=S(J)/S(I)\).
The local comparison with the block and the global comparison
with I give
\[
          (2M)^{-1} z^{1/(2q)}\le C(J)/C\le z^{1/q}.
\]
In particular \(z\ge (2M)^{-2q}\) and
\(C(J)\ge C/(2M)^2\). Apply the split just proved.
Each exclusive part X then satisfies
\[
   C(X)\ge \frac{\beta C}{8M^2}\ge C2^{-d},\qquad
   \frac{S(X)}{S(I)}
        \ge 2^{-e}(2M)^{-2q}\ge 2^{-d}.                      \tag{4}
\]
The first inequality on S uses (2) inside J. All size conditions
here follow on increasing \(C_0\), since
\(2q\log_2(2M)\le d/2+2q\) and
\(e=O(q\log(2q))\). The second bound in (4) simultaneously
limits the two width losses to d and retains a fraction at least
\(2^{-d}\) of the time. The left boundary cannot move by the
closing argument again, as \(|X|\ge T/2^d\ge 4^d\).

The common ranges required by the test and the two dyadic
length bins cost at most \((d+1)^8\) choices. Indeed only two
right endpoints per range are left to specify, for J and the
two exclusive parts. We obtain
\[
                     H_d\ge M/(d+1)^8.                        \tag{5}
\]
The site, k, I and h are independent of d in (3). Thus if
\(B\ge 2^{\epsilon n}\) on a subsequence, choose one fixed
\(q> 8/\epsilon\). There is **one** I at each sufficiently
large width there with \(2^{\Omega_\epsilon(d)}\) pairs for
every d from a sufficiently large constant through
\(\lfloor\epsilon n/16\rfloor\), simultaneously.

To deduce (1) set \(f=\log_2(2dH_d)\). When
\(d\ge 2C_1 f\), take \(q=\lfloor d/(C_1 f)\rfloor\)
with \(C_1\) sufficiently large. This meets the first condition
of (3) and makes (5) impossible. Failure of its second condition
gives (1), using \(\log_2 K=O(d)\) and
\(\log_2 n=O(d+n/d)\). For smaller d the trivial bound
\(\log_2 B\le2n\) suffices.

## Distinct projected rows throughout the pairs

With the earliest-occurrence convention we may impose another
restriction in (1). For each pair J take **only the ranks in the
common range of the two covers**. Require their projected rows
to be different at all outputs of all selected J, even when
comparing arbitrary offsets within one or two pairs. Also impose
this separately on the exclusive left parts using their common
range, then separately on the exclusive right parts. Write D
for the maximum m in this stricter test, using at least one.
Then
\[
                           D\le H_d\le8D.
\]
Consequently the repeated pairs in one enclosing interval on the
exponential subsequence can also have all these restrictions.

To prove this, consider any one of the three lists of disjoint
intervals. Each interval has a fresh start whose word lies
entirely in it. All use the same prefix of the ranks of I and
the same sites \([s,y]\) with \(y\le r\). Use the normalized
prefix rows on their isolated orbit. Each row specifies its whole
orbit by the deterministic and invertible sweep. In isolation
one may pad with sufficiently many zeros since a covered
component is [Catalan](mass-kernel-rank.md#two-simultaneous-maxima).
The site word at j can be read from these ranks alone since the
exterior sites are empty.

First suppose \(y<r\). Extend each interval within I to the
maximal stretch on which site \(y+1\) stays empty. Mass on its
left within the enclosing component stays fixed, so the selected
prefix evolves in isolation on the whole stretch. At least one
end of the stretch abuts a visit to \(y+1\) in I since every
site through r is visited.

The stretches are excursions of this autonomous prefix strictly
below \(y+1\) in physical coordinates, possibly clipped at the
ends of I. In the forward direction the first activation after
the stretch requires a push into the empty site from its left.
The prefix alone would therefore reach that site on that step.
In reverse the first activation is exactly receipt of a positive
excess from the left. This proves the assertion also for the
previous visit. It is the same [excursion
argument](rank-prefix-excursions.md#why-entire-lists-can-be-erased)
at a fixed site threshold throughout.

No prefix row repeats within a stretch, since the isolated
cycle reaches the threshold at least once. Group all intervals
whose stretch contains the first output of I into one class.
Put the rest into another class. In the latter class every
stretch starts immediately after a threshold visit and only
the last can be clipped at its end. If two such stretches
share a projected row, invert the autonomous dynamics to the
previous threshold visit. They have the same start on that
orbit. The first stretch is complete, so it contains the whole
projected history of the second. This contradicts freshness at
j in the second stretch. Thus each class has distinct projected
rows throughout.

If \(y=r\), the prefix is the entire enclosing component.
Let P be its isolated period. Every fresh start on I occurs
in its first P outputs, since a later one has a copy P ticks
earlier there. At most one of the disjoint intervals can extend
past the first P outputs. If the list has at least two members,
drop it if necessary and retain at least half the list. For a
list of one, the default score one already suffices.

Taking the larger class or retaining the intervals inside the
first period costs a factor of at most two at each of the three
steps. If a singleton is reached the bound already follows.
This proves the claimed factor eight. In particular at the split
choose the last output of the left exclusive part as a center.
The projected rows of these centers lie either on different
isolated cycles or more than \(2\lfloor T/2^d\rfloor-2\)
steps apart in both directions. The neighborhoods of radius
\(\lfloor T/2^d\rfloor-1\) are inside the corresponding J
and have disjoint projected rows.

## Checks and a nonempty omitted suffix

The [checker](rank-spread-check.py) takes every interval of
each packed lap through width 14. It tests every pair of sites
with a nonempty open interval between the last visit to one and
the first visit to the other. After removing duplicate choices
of sites and visit times there are 125 forward bridges and 254
reverse bridges. Each intervening strip has distinct rows, follows
the isolated sweep and supplies the claimed activation.

For a concrete lower bound on \(H_4\), use width 37, site 20,
k equal to 32 and the interval \([86016,118784)\). Here only,
times are **zero-based** indices into the ordinary outputs, so
the first row is the result of one sweep. The interval visits
all 37 sites, connects all particles and has 10619 fresh words
using the earliest pooled starts.

Use zero overlap and length 4096 on each side of each pair.
Both sides in every pair connect precisely the first 34 ranks
and visit sites 0 through 32 with them. Site 33 remains empty.
The counts meet the required minimum of 664. Thus \(H_4\ge 3\).

| Pair start | Left count | Right count | Final three positions at start |
|---:|---:|---:|---|
| 86016 | 755 | 2110 | 34, 34, 36 |
| 94208 | 1402 | 1319 | 34, 34, 34 |
| 110592 | 1234 | 1241 | 34, 35, 36 |

The omitted suffix runs through the same five-cycle in three
different phases. All 24576 rows projected onto the first 34
ranks are different, so the stricter score D is at least three
here as well. The example verifies a lower bound only.

    python3 rank-spread-check.py
