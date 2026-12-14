# Repeated forks on the packed lap

The [restricted two-cut maximum P](rank-gap-phrases.md#a-single-rectangle-and-two-cuts-near-its-right-edge)
can exceed one even when both cuts are as far to the right as
possible and the top witnesses lie on the same side of the midpoint.

The following values use site 24 for the lower bound. Labels give
the left endpoint, cut, right endpoint, marked site and dyadic
duration scale. The upper bound covers all sites.

| Width | Period | P | Top | Terminal |
|---:|---:|---:|:---|:---|
| 43 | 2232314 | 2 | (0,41,42,39,14) | (0,40,41,37,11) |
| 45 | 729889 | 2 | (0,44,45,43,15) | (0,43,44,40,12) |
| 49 | 94695837 | 4 | (0,48,49,45,14) | (0,47,48,41,11) |

At width 49 the inequality is \(2(49-47+14-11)=10<11\).
Here are the four occurrences. Each terminal is a direct child
with at least four descendant phrases. Times use ordinary outputs
starting at one.

| Top witness | First terminal ends | Second terminal ends |
|:---|---:|---:|
| (39051061,39083563] | 39057513 | 39070882 |
| (43458806,43486328] | 43464217 | 43468930 |
| (51209510,51237032] | 51229209 | 51234702 |
| (55612275,55644777] | 55627488 | 55641403 |

In particular the first two top witnesses end before the midpoint
and have different durations, 32502 and 27522. Their repetition
cannot be attributed just to the two orientations of a single
witness. These finite examples leave the growth of P open.

## A geometric upper bound with polynomial storage

Ignore the marks' first-occurrence requirement, phrase weights
and the actual parent links. For each top label and terminal label
count the top occurrences with two terminal witnesses inside,
both ending strictly before the top closes.
Require the same left endpoint a, top cut d, terminal cut c,
terminal right endpoint at most d, and
\[
                     2(b-c+s-t)<t
\]
for top right endpoint b and top and terminal scales s and t.

The maximum count, taking at least one, bounds P above. Indeed a
descendant with left endpoint a must lie to the left of the top
cut, by [nesting](rank-gap-forest.md#why-the-first-occurrences-fit-together).
The two terminal witnesses have the same cut, so are disjoint.
Hence \(s\ge t+1\). Since \(b\ge d+1\) and \(d\ge c+1\), every
qualifying terminal satisfies
\[
                      t>2(d+2-c)\ge 6.
\]
Thus only gaps of at least 128 outputs need labels.

Scan the lap in increasing time, updating last-contact times at
all cuts before processing any labels for this output. When a
witness closes, derive its range by expanding across cuts with
last contact strictly later than the witness's starting boundary.

* At each prospective top cut d keep frequencies of eligible
  terminal labels since d last met. Insert a terminal if its
  right endpoint is at most d, its scale passes the last displayed
  test, and the last contact at d is at or before the terminal's
  starting boundary.
* When d meets, count one copy for every label of frequency at
  least two satisfying the left-endpoint and scale conditions
  with this top. Clear the frequencies at d. A terminal ending
  on this same output cannot qualify since d must be free on
  its witness.

This counts each top once per eligible pair of labels. There
are only polynomially many labels since all scales are below
\(2n\). Each count uses \(O(n)\) bits. The scan still costs at
least the duration of a lap. At the three widths there are
respectively 2, 4 and 67 distinct label pairs with positive
count, and the largest counts are the P values in the table.

## Certifying phrase weight without parsing the lap

Suppose a contact at cut c has witness \((u,v]\) and rank
range \((a,b]\). Choose \(u<g<r<v\) such that **each** cut
strictly between a and c meets in both \((u,g]\) and \((r,v)\).
Suppose only ranks in \((a,c]\) can occupy site j during
\((g,r]\). If this interval contains m disjoint fresh
nonconstant words at j, the contact has at least \(m-1\)
descendant phrases.

Indeed [each word contains a phrase end](rank-gap-phrases.md#phrases-pooled-across-sites).
After the first such end, at least \(m-1\) complete phrases
are inside \((g,r]\). Follow any of these phrases up the tree.
Its initial component is inside \((a,c]\). As long as its current
range is strictly smaller, an exterior cut is internal to
\((a,c]\). Such an exterior stayed free throughout the current
witness, which contains the phrase. Its meeting in \((r,v)\)
must therefore still be ahead. The outer cuts a and c cannot
meet until v at the earliest. Hence the next parent uses an
internal cut before v. That cut met in \((u,g]\), so its new
witness starts after u and stays on this same side of c. The
range strictly grows. Once the range is \((a,c]\), its next
parent is precisely the contact at c on output v. The argument
also works with the two sides exchanged.

The [checker](rank-gap-forks.cpp) gives each terminal's u, v,
parent time and g. It uses \(r=g+1500\) and five consecutive
length-300 words. It checks both covers and that particle
\(c+1\) stays strictly to the right of site 24 in the middle.
The terminal's sole exterior is the top cut. The checker verifies
that its next contact is the specified top. The phrase attachment
argument in [the pruned forest](rank-gap-phrases.md#attach-to-the-actual-first-occurrence)
then guarantees first occurrences for all these marks.

To certify freshness the checker replays the lap up to the last
target word, scanning all length-300 windows in order of ending
time and then site. It compares polynomial hashes modulo
\(2^{64}\), requiring the first hit of each target hash to be at
the specified occurrence. A collision could cause rejection.
Equal words always have equal hashes, so acceptance proves the
required absence of earlier copies.

```sh
g++ -std=c++17 -O3 -Wall -Wextra rank-gap-forks.cpp -o /tmp/rank-gap-forks
/tmp/rank-gap-forks
```
