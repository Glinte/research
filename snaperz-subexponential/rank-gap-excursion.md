# Repeated full covers or records at a free gap

Take A from the [one-site phrase bound](rank-gap-phrases.md#a-single-rectangle-and-two-cuts-near-its-right-edge).
Suppose A is exponential on a subsequence. Then on those packed
laps one must see at least one of the following patterns at
exponential size. The rectangle, site and pattern can depend
on the lap.

* **Repeated full covers.** At one site in one free rectangle
  there are exponentially many distinct words U, each repeated
  exponentially many times **in that rectangle** at that site.
  The copies can overlap but each contains its own disjoint
  full cover of the rank range. Each U has two different left
  extensions and two different right extensions with full
  coverage, allowing the left boundary as a special letter.
* **Many projected excursions.** At one cut and one stationary
  height, exponentially many different complete excursions on
  the prefix, or different autonomous right rows or gap lengths,
  occur on the side specified below.
* **Opposite contact records.** Even after fixing the entire
  observed side of one such excursion and its duration, some
  cut on the other side has strictly decreasing contact distances
  on an exponentially long subsequence of the same kind of hit.

In the last two alternatives the hits carry a rare site word
reaching just one frame beyond an opening or a closing contact.
Its interior already covers the whole rectangle. The large
number of projected excursions on the left would have to be
disjoint even in their sets of rows. A single cut suffices,
including when contacts finishing full coverage are concentrated
at [the edges](rank-gap-edge.md).

The point of using the same rectangle for all the copies in
the first alternative is that one sees a **single isolated
trajectory**, with no comparison against an unrelated gap or
another site. The bound is sufficient. No growth estimates for
these tests on packed inputs are known.

## A local rarity threshold

Use an arbitrary fixed rectangle with both exterior cuts free,
and local ranks \(1,\ldots,w\). Fix one site j of observation
visited by a rank in the rectangle, and use its actual three-bit
word \(W_j\). Require the rectangle to contain at least one
cover. The exterior cuts are free throughout, so the word at j
is readable from these ranks alone.
An interval is a cover if every internal cut makes contact
somewhere on it. Use the same site, rectangle and rank range
for every comparison below.

Choose any integer \(H\ge 1\). Call an occurrence of \(xUy\)
eligible if x and y are single letters, U is nonempty and
the interval of **U alone** is a cover. Call it rare if there
are no H eligible occurrences of \(xUy\) starting earlier that
can be assigned disjoint full covers inside their respective
interiors. Require the earlier starts to be distinct. The earlier
intervals themselves can overlap, including with the current one.
Only disjointness among the chosen subcovers is needed.

Let C count different words U for which there is an eligible
rare \(xUy\) satisfying both of the following.

1. There are H earlier copies of \(xU\) with disjoint full
   covers inside their respective copies of U. At least one of
   these copies is followed by a letter different from y.
2. There are H earlier copies of \(Uy\) with disjoint full
   covers inside their respective copies of U. At least one
   is preceded by a letter different from x.

Earlier is relative to the indicated part of the current
occurrence, again requiring distinct starts. For condition 2
allow the left end of the rectangle as one extra preceding letter.

## Excursions at one cut

Fix a cut c internal to the rectangle and a maximal run of D
free outputs there with a contact at each end. Use \(D\ge1\)
and write the free outputs as \(s+1,\ldots,t-1\).
Keep the run only if the frames from \(s-1\) through \(t+1\)
lie in the rectangle. Rank \(c+1\) stays at q on the free
outputs. At s ranks c and \(c+1\) occupy \(q-1,q\).
At t they both occupy \(q-1\).

Choose one orientation.

* At a **close** use anchor t. Let r be the least length of
  a cover ending at t, at most \(D+1\).
* At an **opening** use anchor s. Let r be the least length
  of a cover starting at s, at most \(D+1\).

Ignore a hit in an orientation if no such length exists.
For the close consider the words of lengths \(L+2\) ending
at \(t+1\) for \(r\le L\le D+1\). For the opening use the
same lengths starting at \(s-1\). Retain only hits having
**at least one rare occurrence** among these words.

For a fixed c, q and orientation group the hits by the
following data, called their type.

* If \(j<q\), use the row of ranks 1 through c at \(s+1\),
  normalized at the first particle.
* If \(j\ge q\), use D and the normalized row of ranks
  \(c+1,\ldots,w\) at \(s+1\).

Let \(Y\) be the largest, over c, q and orientation, of
\[
             \sum_{\text{types }v} L_v ,
\]
where \(L_v\) is the longest strictly decreasing subsequence
of the r values at retained hits of type v in chronological
order. Take zero for empty sets.

## Bound

Use maxima of C and Y over the allowed rectangles and sites.
There is an absolute constant such that
\[
                  A\le O\big(n+H(1+C+n^2Y)\big).             \tag{1}
\]
In particular to bound A subexponentially it suffices to show,
for every fixed positive rational \(\alpha\), subexponential C
and Y at \(H=2^{\lceil\alpha n\rceil}\). This would leave the
[nearby-cut test](rank-gap-phrases.md#a-single-rectangle-and-two-cuts-near-its-right-edge)
for the support counter. For the exponential alternatives at
the start, take \(\alpha\) less than half an exponential rate
of A. If Y is exponential, either there
are exponentially many types or some one type has an
exponentially long decreasing subsequence.

**Proof.** Take disjoint full covers at one site and rectangle
counted by A. They are fresh even in the pooled order since
each contains a finished phrase. Group them into successive
triples. The entire interval from the beginning of the first
through the end of the third in a triple is eligible, by its
middle cover. It is rare for any H. In each triple take a
shortest eligible rare subinterval \(xUy\). The selected
intervals are disjoint.

There are at most \(8^3H\) choices with \(|U|=1\), since a
fixed eligible word can occur among the selections at most H
times by rarity and disjointness. For longer U examine the two
shortenings \(xU\) and \(Uy\).

If both are eligible, neither is rare by minimality. Take H
earlier copies of each as in the rarity test. Each list has
disjoint full covers inside its occurrences of U, since even
the interiors of the shortenings contain these subcovers.
If all copies of \(xU\) were followed by y, the resulting
full occurrences would contradict rarity of \(xUy\). Indeed
all the disjoint subcovers remain inside U after extension.
The same reasoning applies on extending \(Uy\) back a frame,
using the boundary convention. Thus U is counted by C. For
each U, at most \(8^2 H\) selected intervals can use it, by
the choices of x and y and disjointness of selections.

If a shortening fails eligibility, its missing cut c is
contacted only on the last or only on the first frame of U.
For a last-only contact at t the other \(|U|-1\) frames of U
are in the preceding free gap, so this is precisely a close
candidate with \(L=|U|\). A first-only contact gives the
opening case. A gap meeting the margin where the full padding
is unavailable costs at most two selections per cut per
orientation. Only the first or last gap can be affected, and
two selected intervals cannot use the same anchor. This costs
\(O(n)\).

In the opening and closing case the free-output site words
agree for every pair of hits of the same type. The right
head is fixed at q and the left side stays at or below
\(q-2\). Thus the [free separation rule](rank-gap-novel.md#the-interval-and-its-particles)
applies. Even at \(j=q-1\) the word is fixed, since S is zero
and U in the three-bit observation is one. On the left the
first position in the rectangle is constant, and the isolated
trajectory from the supplied row determines D by first reaching
\(q-1\) with rank c. The right side has its initial row,
starting site q and duration supplied. In particular **D is
fixed in a type**.

Classify the hits further by the three letters at \(s,t,t+1\)
for a close and \(s-1,s,t\) for an opening. There are at most
\(8^3\) choices. Within a class all the padded words at common
length L agree. For a nondecreasing subsequence of r, take
the rare word of the last hit at its length \(L+2\). Every
earlier hit on that subsequence supplies the identical word
with interior coverage, since its r is at most L. With \(3H\)
earlier hits one can take every third to get H disjoint copies.
Indeed distinct anchors in this class have spacing at least
\(D+1\), and the word length is at most \(D+3\). This
contradicts rarity.

Consequently each such list has no nondecreasing subsequence
of length \(3H+1\). Color each entry by the longest nondecreasing
subsequence ending there. Each color is strictly decreasing,
so at most \(3H L_v\) hits occur in a fixed class of a type v.
Summing gives the Y term of (1).

## Overlapping copies imply periodic full covers

For each U counted by C, take one list of H copies and write
m for the largest number of disjoint U intervals in this list.
If \(m<\sqrt H\), some output belongs to at least
\(H/m>\sqrt H\) copies. Indeed greedy interval stabbing at
the earliest remaining finish uses m points. The starts of
those copies lie within a span of \(|U|-1\). Two consecutive
ones therefore have distance at most
\((|U|-1)/(\sqrt H-1)\) for \(H>1\). This distance is a
period of U by overlap. Their entire group of intersecting
copies also fits into a single rectangle interval of length
less than \(2|U|\) containing more than \(\sqrt H\)
disjoint full covers. Thus one may separate disjoint repetitions
from high powers with many contacts.

## What the two excursion alternatives require

All rank rows of the rectangle here are Catalan after
translation, since the rectangle contains a cover. Truncating
to the first c ranks preserves that property. On the left
the projected free rows form a
[whole strict excursion](rank-prefix-excursions.md#why-entire-lists-can-be-erased)
below the same height \(q-1\) in absolute units. Different
initial rows therefore give disjoint sets of projected rows.
In particular at common lower duration B there can be at most
\(\operatorname{Cat}(c)/B\) such types. One may use
\(\operatorname{Cat}(c)\) for the upper bound on D as well.

On the right the supplied row is Catalan after translation.
Every cut in this strip meets during the free run and the
anchor combined. The first particle has maximum q there.
The [successive maximum bound](rank-gap-edge.md#deleting-the-last-frame)
gives the claim. If many types use the same normalized right
row, they require equally many different gap lengths, each
coming from a distinct excursion on the left.

Finally, r is one plus the largest contact distance from the
anchor measured into the gap, taking zero for a contact at
the anchor. All such distances on the observed side are
fixed by the type. The left row evolves in isolation up to
and including the close and recovers the opening by inversion.
The right row also recovers the opening by inversion. At the
close update the right strip with its left predecessor now
at \(q-1\). This determines all contact tests on the indicated
side. Thus in a strictly decreasing list of r, apart from
possibly its last member, the maximum distance must be attained
on the opposite side. One fixed cut there attains it on at
least a \(1/n\) fraction of those members. Its distances are
strictly decreasing. This proves the claimed record restriction.
