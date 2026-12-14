# Which first contacts carry new site words?

The [forest of first occurrences](rank-gap-forest.md) counts
normalized rows. One site can see much less. We can mark just
the branches that bring new factors to **one fixed site**, even
when a copy at any other site counts as old. This gives another
necessary and sufficient condition for the
[support counter's bound](support-mirror.md#counting-from-support-words).

There are two quantities to bound. One is the number of immediate
children of one retained interaction. The other concerns a binary
tree of **any one fixed depth** in a narrow range of widths. Its
terminal interactions must all carry many new words at that same
site. Long durations alone can be ignored.

## Phrases pooled across sites

Use the ordinary words \(W_j\) on outputs 1 through p as in the
[two halves test](rank-gap-novel.md). Use B there, the largest
nonconstant factor count divided by length, taking at least one.
For any nonconstant word order occurrences by starting time,
breaking ties by increasing site. Call the first occurrence fresh.
Overlaps count, including earlier starts that finish after the
current start.

At each site separately take the shortest fresh nonconstant
prefix, then repeat on the remaining suffix. Stop when no such
prefix exists. These finished phrases are disjoint. Let Z be
the maximum number at one site, taking at least one. Then
\[
              B\le nZ,\qquad Z\le 2n(3B+4).                   \tag{1}
\]
Indeed extending a fresh occurrence on either side preserves
freshness. Thus the procedure takes a maximum set of disjoint
fresh intervals by the earliest finish rule. Every fresh interval
contains a phrase end. Otherwise extending it back to the last
restart would have finished another phrase by then. Each length-k
word therefore has its first occurrence among at most nkZ starts.

Conversely group the phrases by lengths in \([k,2k)\) with k
a power of two. As in the
[one-word bound](local-history.md#4-bounding-the-number-of-phrases),
extend each to length \(3k\) at the same site, using each of
the k offsets from 0 to \(k-1\) on the left. At most four phrases
of this group are too close to the ends. All extension starts are
different by disjointness. All extensions are fresh, hence distinct.
This gives at most \(3B+4\) phrases per group, proving (1) since
\(p<4^n\).

## Attach to the actual first occurrence

Fix j. For every phrase use the connected component of j over
its outputs, joining ranks at cuts that meet at least once.
By the [site observation rule](rank-gap-novel.md#the-interval-and-its-particles)
j is occupied somewhere in the phrase, its component is unique
and the entire word is readable inside the component.
Attach the phrase as a new leaf at the first contact **after**
the phrase at either exterior of this component. Use the
smaller cut on a tie. Use the artificial root for a full-width
component.

The parent contact's witness contains all the phrase outputs,
since its cut stayed free there. Its component strictly contains
the phrase component. Every ancestor thus contains the phrase
in time and rank. Moreover each such real contact is the
**first occurrence of its normalized mark**, with exactly the
tie rule of the forest.

To see this, a copy of the mark reproduces its normalized
witness by [isolated inversion](rank-gap-forest.md#mark-a-contact-on-either-side).
It reproduces the phrase at a translated site, since the free
exteriors suffice to read all three bits there. A copy at an
earlier output contradicts freshness. For a copy at the same
output with smaller cut, durations agree. Both rank ranges
are components of the **same union of contacts**. If equal,
the relative marked cut would give the same absolute cut.
Thus the copy is strictly to the left, with a strictly smaller
site for the translated phrase. This too contradicts freshness.

So the selected forest requires no extra copies for ties or
overlaps. Delete every real vertex with no phrase below it.
Let \(z(v)\) count descendant phrases. It is at most the
duration of the witness, and all positive real vertices together
number at most n times the number of phrases. Use a separate tree
for each site, always with the same pooled first-occurrence rule.

## A bounded-depth test

Let E be the maximum degree **toward children** in these trees,
including the root and counting phrase leaves as children.
Take at least one. For a fixed integer \(h\ge1\) use the
[local binary profiles](rank-gap-forest.md#a-test-with-one-group-and-one-binary-tree)
of these trees on **real vertices only**. More explicitly,

* on each path select h binary splits and then a terminal,
  skipping arbitrary levels but using two different immediate
  child subtrees at each split,
* at each selected level require agreement of the rank interval,
  marked cut, marked site and time scale \(\lfloor\log_2
  (\text{duration})\rfloor\) over all branches,
* keep the same left endpoint over the whole profile. For some
  integer d the width plus time scale drops by less than d
  from top to bottom and all terminal durations are at least
  \(4^d\).

Let \(V_h\) be the largest **minimum** terminal z in any such
profile at any one site, taking one if absent. Then
\[
 \max(E,V_h)\le Z,\qquad
 \log_2 Z\le \log_2(1+V_h)+O\big(r\log(2+n/r)\big),
 \qquad r=\sqrt{hn\log_2(2E)}.                              \tag{2}
\]
In particular B is subexponential if and only if E and
\(V_h\) are subexponential for one fixed h. Also \(V_h\le2T_h\)
for the unpruned duration test. The site bound never requires
an estimate on the total number of first marks.

**Proof.** Each child carries a different phrase, proving the
first inequality. If \(r\ge n\), use \(Z\le p<4^n\). Otherwise
take \(d=\lceil r\rceil\) and
\(L=\max(4^d,1+V_h)\). In the tree for a site attaining Z,
keep the artificial root and the U real vertices with
\(z\ge L\). This is closed under parents. At the first edge
leaving this tree there are fewer than L phrases below, so
\[
                       Z\le (1+U) E L.
\]
This also holds for a site with no finished phrases.

For a profile of the U vertices group its real levels into
consecutive bins of d values of width plus time scale. There
are at most \(\lceil3n/d\rceil\) bins. Each bin has at most h
levels. Otherwise take the first \(h+1\) in the bin below a
single top occurrence, retaining two branches at each split
and stopping on the last chosen level. The left endpoint
cannot change by the
[closing bound](rank-gap-forest.md#only-long-histories-in-a-narrow-band),
since every witness lasts at least \(4^d\). This would give a
local profile with all terminal weights above \(V_h\).

Consequently every product of arities is at most
\(E^{1+h\lceil3n/d\rceil}=2^{O(r)}\), paying once for the
artificial root. The [profile identity and count](rank-gap-forest.md#counting-the-profiles)
apply to this pruned tree without change. They give
\(\log(1+U)=O(r\log(2+n/r))\), including the case U zero.
Substitution proves (2).

## Demand many copies of one branching pattern

A large \(V_h\) might come from just one split near the middle
of a lap. We can ignore even a subexponential number of exceptional
tops.

At one site, fix **all** the labels of a local binary profile
with h splits. Let \(P_h\) be the largest m, maximizing over such
choices, for which there are m different top occurrences of
this profile, each with at least m phrases under **every**
terminal. Take one if absent. These occurrences are disjoint
in time since the top cut is common. For fixed h,
\[
  P_h^2\le Z,\qquad
  \log_2 Z\le 2\log_2(1+P_h)+O\big(r\log(2+n/r)\big).        \tag{3}
\]
Thus E and \(P_h\) also give a necessary and sufficient test.
For example one may take h equal to one, so only two contact
labels are specified. The growth of these quantities on packed
laps is open.

For the lower bound select one terminal at each top. Their
phrase sets are disjoint. For the upper bound repeat the proof
of (2) with \(L=\max(4^d,1+P_h)\). In the tree of U retained
real vertices there are at most
\[
                  K=(2n^5)^{h+1} P_h
\]
possible top vertices for any qualifying local binary profile
combined. Indeed there are at most \(2n^5\) labels per level,
and a fixed profile has at most \(P_h\) tops by the weight
threshold. Delete all these vertices, keeping their descendants
as separate trees when necessary. At most \(1+EK\) components
remain, including the component of the artificial root. None
can realize a qualifying local profile. The same bin and profile
count as before bounds each component's size by
\(2^{O(r\log(2+n/r))}\). Hence
\[
             U\le K+(1+EK)2^{O(r\log(2+n/r))}.
\]
Using \(Z\le(1+U)EL\) proves (3), absorbing the polynomial
label cost for fixed h.

One can also restrict the top witness to avoid any specified
polynomial number of output times. Each excluded time removes
at most one possible top per cut, since consecutive witnesses
at that cut are disjoint. Add just this many exceptional tops to
K. In particular one can test the two sides of the lap midpoint
separately.

## A single rectangle and two cuts near its right edge

There is a version that uses no degree calculation, and for
which even the terminal cut must be near the right edge.

**One rectangle.** Take any rank interval inside the packed
lap and a time interval with both exterior cuts free. At one
site j, count disjoint subintervals of outputs where

* the component of j uses exactly that rank interval,
* the site word there is nonconstant and fresh in the pooled
  order, and
* the lengths all lie in one dyadic bin.

Take F to be the maximum, at least one. No phrase parsing is
needed for this test. Then
\[
                        E\le 2n^3 F,\qquad F\le Z.             \tag{4}
\]
The second inequality follows by the earliest finish rule. For
the first, group the children of one vertex by absolute range.
A real parent's cut is just outside any such range, so there
are at most \(n-1\) choices. At the artificial root there is
one. For each range, all witnesses lie in one free rectangle
from their earliest start through the output just before the
parent, using the full lap at the root.

Group further by the marked cut, reserving one extra choice
for direct phrase leaves, and by the dyadic duration. There
are at most n cut choices and \(2n\) duration choices.
Phrase leaves are disjoint by construction. Real witnesses
within a group are disjoint by the common cut. Each contains
a fresh phrase at j from that very range of ranks or a
subcomponent, so the entire witness word at j is fresh.
All its ranks are joined on the witness. This proves (4).

**Two nearby cuts.** In \(P_1\), require the top label to
have right endpoint b and time scale s, and the terminal
label to have cut c and time scale t, satisfying
\[
                         2(b-c+s-t)<t.                         \tag{5}
\]
Call the restricted maximum P, again taking at least one.
Here c is to the left of the top cut. In units of ranks the
distance all the way from b to the **second cut** has replaced
the smaller drop in width.

For a proof use d from (2) with \(h=2\). Keep vertices with
weight at least \(\max(4^d,1+P)\) and delete exceptional tops
as in (3), this time just for the restricted one-split profiles.
If three levels occurred in a bin, their left endpoints would
be equal. Every second-level mark would split to the left of
its cut c. Thus the third-level right endpoint is at most c.
Writing u for the third-level scale gives
\[
                 b-c+s-t < d,\qquad t\ge u\ge 2d.
\]
The first two levels, stopping on the second, would realize a
deleted profile. Thus the bound of two levels per bin still
holds. In particular, with \(r'=\sqrt{n\log_2(2nF)}\), we have
\[
   \log_2 Z\le 2\log_2(1+P)+O\big(r'\log(2+n/r')\big).
\]

Hence **F and P are together subexponential exactly when the
one-site support bound is**. F tests the number of new words
inside one group and P tests repeated branching between two
nearby cuts, retaining the phrase weights. For instance the
width 39 example below fails (5) since \(b-c=22\) and \(t=8\).

**Whole phrases suffice.** Let A count the same disjoint
subintervals as F, but drop the dyadic length restriction and
require each subinterval to be a union of consecutive finished
phrases at j. Then
\[
                 F\le 3A+2,\qquad A\le 2n F,\qquad A\le Z.
\]
For the first inequality group disjoint subintervals in triples
in time order. Each contains a phrase end by (1). From just after
a phrase end in the first through a phrase end in the third is
a union of whole phrases. It includes the middle subinterval,
hence all the required contacts. No exterior can meet on it.
Different triples remain disjoint. Conversely any such union
is fresh since it contains a fresh phrase. Grouping by length
gives the second inequality. Thus one may use A and P as the
two tests.

To compute A scan the phrases backward. For every cut track the
next phrase containing a contact there, using a common sentinel
at the end. For a fixed starting phrase take a rank visiting j
and grow its component through the first phrase. Each time the
component changes, record the earliest possible last phrase
for this range. To grow further jump to the earlier of the two
next exterior contacts, merging all cuts already seen on the
enlarged block. At most n ranges arise per start.

Group the candidates by rank range and next exterior contact
index. This last index distinguishes the maximal free intervals
at phrase boundaries. Starting from the right, take a candidate
if its earliest possible finish precedes the previously chosen
start. This greedy choice maximizes the number of disjoint
blocks by choosing the latest possible start each time. The
[tests](rank_gap_phrases_tests.py) also enumerate all pairs of
phrase boundaries, grouping by the previous exterior contact
and choosing the earliest finish, through width 15.

## Exact scans

The [suffix scanner](rank_gap_novel.cpp) concatenates the site
words with separators. In suffix order link every suffix to its
two neighbors, retaining adjacent common prefix lengths. Remove
the starts in reverse order of (time, site). At removal the longest
match with any earlier start is the larger of the two neighboring
matches. Joining the neighbors gives the smaller of those matches.
Separators cannot falsely complete a phrase, since a match reaching
the separator already covers the remaining suffix.

At a restart take one more letter than the longer of this match
and the initial constant run, stopping if there are too few letters.
The scan takes linear work in the total length of the words after
the full lap has been generated. Its output gives the one-based
end times of the finished phrases at each site.

The [tree scanner](rank_gap_phrases.py) indexes contacts, then
finds the ancestors of these phrases on demand. For any binary
profile it keeps the best minimum terminal weight in each subtree.
To fork, take the second largest such weight among the children.
To skip, take the largest. A suffix of a local profile with at
least one split still satisfies the same band condition, so other
profiles with a split can be discarded. The [tests](rank_gap_phrases_tests.py)
compare the ends with literal pooled factors, the ancestors with
the complete first forest and the scores with separate searches
at every weight threshold.

    g++ -std=c++17 -O3 rank_gap_novel.cpp -o /tmp/snaperz-novel
    /tmp/snaperz-novel --phrases $(seq 2 42) 50 69 > /tmp/ends
    python3 rank_gap_phrases.py /tmp/ends
    python3 -m unittest rank_gap_phrases_tests rank_gap_novel_tests

## Measurements on the packed lap

Every column takes a maximum separately over the observed site.
Real counts the retained real vertices in one site's entire tree.
Direct and children count phrase and real children respectively at
one vertex, so their maxima need not sum to E.

| n | Z | Real | E | Direct | Children | \(V_1\) | \(P_1\) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 19 | 33 | 5 | 28 | 25 | 4 | 1 | 1 |
| 25 | 34 | 9 | 28 | 25 | 8 | 1 | 1 |
| 31 | 2049 | 498 | 375 | 188 | 196 | 4 | 1 |
| 35 | 3541 | 829 | 302 | 125 | 190 | 5 | 1 |
| 37 | 8482 | 2022 | 218 | 102 | 164 | 36 | 2 |
| 39 | 16960 | 4292 | 892 | 371 | 666 | 19 | 4 |
| 41 | 8618 | 2221 | 183 | 73 | 130 | 71 | 2 |
| 42 | 3282 | 821 | 540 | 260 | 301 | 2 | 1 |
| 50 | 5786 | 1486 | 251 | 145 | 131 | 4 | 1 |
| 69 | 10707 | 3116 | 251 | 145 | 134 | 416 | 1 |

Through width 42 only 37, 39 and 41 have \(P_1>1\).
Both depth-two scores are one through 42 and at 50 and 69.
The default one does not certify existence.

At width 39 take site 16. The top label is \((0,37,38,34,10)\)
and the terminal label \((0,16,37,15,8)\). Here are four
top occurrences with two direct child witnesses apiece, all
terminal durations 436. At the first top a third child also
qualifies. The unequal scores within a row are allowed.

| Top closing output | Duration | First close | Phrases | Second close | Phrases |
|---:|---:|---:|---:|---:|---:|
| 253422 | 1749 | 252208 | 5 | 252676 | 5 |
| 264332 | 1379 | 263455 | 8 | 263922 | 5 |
| 443021 | 1379 | 442509 | 5 | 442976 | 6 |
| 454301 | 1749 | 453287 | 6 | 454223 | 8 |

At width 69, site 27 gives the largest single score of 416.
The top is the cut 66 contact at 687119 of duration 249224.
The two cut 64 witnesses have duration 20644 and end at 534416
and 611244 with 501 and 416 phrases respectively. Their times
obey \(534416+611244-20644=p+69-64\), the offset in the
[rank reflection](peak-gap-reflect.md). The top straddles the
midpoint and would disappear in the restricted test above.
At this width the [unpruned forest](rank-gap-forest.md) has
969867 real vertices. Pruning to one site can substantially
reduce the measured count even when the visible split has
large weight.

For the version with two nearby cuts, P is one throughout the
same scan, including the default for an empty test. Here A is
the largest number of disjoint blocks of complete phrases in one
rectangle. The corresponding range is given as \((a,b]\).

| n | A | a | b | Site |
|---:|---:|---:|---:|---:|
| 19 | 25 | 0 | 16 | 11 |
| 25 | 25 | 0 | 16 | 11 |
| 31 | 235 | 0 | 31 | 23 |
| 35 | 199 | 0 | 35 | 23 |
| 37 | 151 | 0 | 37 | 26 |
| 39 | 619 | 0 | 39 | 25 |
| 41 | 117 | 0 | 41 | 32 |
| 42 | 344 | 0 | 42 | 20 |
| 50 | 168 | 0 | 40 | 23 |
| 69 | 168 | 0 | 40 | 23 |

The matching maxima in the table come with identical particle
histories. At widths 50 and 69 the winning gap for the first
40 particles consists of outputs 73179 through 129893 and
73198 through 129912 respectively. The 56715 prefix rows
agree term by term. At site 23 all 844 phrase ends in this
gap agree after subtracting n from the time. At widths 19
and 25 the first 16 particles likewise agree over outputs
19 through 453 and 25 through 459, and all 30 ends at
site 11 agree after the same adjustment. These are finite
comparisons. The phrases use a dictionary pooled over the
entire lap, so even identical rows within a gap would not
by themselves force equal phrase ends.
