# Only the hidden particles on the leaf intervals remain

The [chronological graph](rank-gap-leaves.md) with M productive
vertices partitions the ordinary outputs into consecutive blocks.
It describes the entire left part of the motion in each block.
The missing information consists of independent groups of particles
on the right. **One interval per vertex suffices**, even when a
vertex occurs many times, or its preceding gap is much longer.

Here are two ways to charge that information. They use the
[merge counter](rank-merge.md) or the
[site counter](local-history.md), each starting from n alone.
The graph need not be provided to either algorithm.

## Partition the rank and time rectangle

Let \(n\ge2\). Use one-based particle ranks, zero-based sites and
outputs \(1,\ldots,p\). For each productive vertex \(v=(a,y)\)
let \(b=|y|\). Its word is the sequence of the first b particle
positions on its consecutive interval of descendant leaves.
Its length \(l_v\) is the leaf count. This word is intrinsic to v.
Indeed the [leaf offsets](rank-gap-leaves.md#last-leaves-and-their-ages)
are fixed relative to the event tick t, and the isolated inverse
on y recovers all b positions back through these leaves. The
right cut b, if present, stays free throughout.

A cut-one vertex writes just y. Otherwise let s be the previous
contact at cut a. Its children have width a and occur strictly
between s and t. All leaves of v are in that same open interval.
There are two contributions throughout those \(l_v\) outputs.

* For ranks 1 through a concatenate the words of the children
  in their chronological order. Each such child supplies exactly
  the required a positions.
* Ranks \(a+1,\ldots,b\) stay separated from those on the left.
  Particle \(a+1\) stays at \(q=y_a+1\), where \(y_a\) is the
  position of particle a at the closing contact. All the first
  a positions are at most \(q-2\).

On the right split again wherever two adjacent particles never
meet on this leaf interval. Call each remaining group a **piece**,
including singletons. Its first position is fixed. It evolves
autonomously, and all its internal cuts meet during the interval.
By the [maximum argument](mass-kernel-rank.md#two-simultaneous-maxima)
its rows are Catalan after subtracting the first position. Its
site support stays strictly below the fixed first position of
the next group whenever present. Thus for any one site, take its
occupancy from just one group throughout, padding with zeros.
This applies also at the boundary b of the vertex. Unused sites
in a normalized Catalan row can overlap the next group's sites.
They represent constant zeros in the isolated row.

Concatenating the full-width sinks gives the entire lap. This
description partitions every occurrence of every rank at every
tick.

## Two bounds for the same partition

Define the following maxima, taking at least one for D and H.

* \(D_*\) is the largest factor ratio of **one site's occupancy
  in one piece** over its leaf interval. The ratio is the maximum
  over k of the number of different length-k substrings divided
  by k. There is no wrapping.
* \(J_*\) is the largest [endpoint count](rank-merge.md) in one
  piece. Allow all its contiguous rank ranges but require the
  whole witness inside the leaf interval. Take zero for no pieces.
* H is the maximum number of distinct joint rows in one piece
  over its interval. For width r this is the smaller of \(l_v\)
  and its own cycle length, hence at most
  \(\min(l_v,\operatorname{Cat}(r))\).

Let D be the largest individual site ratio on all ordinary
outputs, including the return. Omitting that output and reversing
as in the site counter changes D by at most one. Then
\[
\begin{aligned}
 D_* &\le D\le M(1+D_*), & D_*&\le H,\\
 J_* &\le J\le 2n^2M+\sum_{\text{pieces }C} J(C)
          \le 2n^2 M+n M J_*, & J_*&\le n^2 H .
\end{aligned}                                                    \tag{1}
\]
The sum uses one representative per vertex. Every isolated site
word is an actual substring at its absolute site or identically
zero. Every local witness is valid globally by the free exteriors.
These give the lower bounds. A k-factor entirely inside a piece
is determined by its starting row and the site. A local endpoint
is determined by its final row and two rank boundaries. These
give the bounds using H.

For the other inequalities use the
[contiguous shared child lists](rank-gap-leaves.md#sharing-ordered-lists-in-linear-size).
The concatenations of children and of sinks together take at
most M distinct binary joins of sequences of rows. This count
uses the inclusion trees directly, with no last-letter replacements.
For a fixed site each vertex contributes either a single letter,
a constant zero word, a word in one piece, or a reference to
its joined left word. A length-k factor can lie in one of the
at most M terminal words, or cross one of the joins in at most
\(k-1\) ways. This proves the D bound.

For J follow a witness down these same operations. A spatial
split cannot cross its range since the splitting cut remains
free. Charge a witness contained in one piece there, or one
reaching a leaf to its single row with at most \(n^2\) rank
ranges. If the witness straddles a time join, take a cut j that
makes its first contact at the final output of the witness. This
output must be the **first** contact at j on the right of that
join. It is fixed by j and the joined word. For this output
the possible ranges containing j are nested. Each is the whole
connected component of j in the contact union since the chosen
start, and earlier starts can only enlarge it. There are fewer
than n ranges per j and fewer than n choices for j. Thus each
join contributes at most \(n^2\) endpoints, proving (1).

In particular the merge algorithm takes
\(\operatorname{poly}(n)M(1+J_*)\) bit work. The site algorithm
takes \(\operatorname{poly}(n,M,D_*)\) bit work. Since
\(M\le(n-1)J\), subexponential J is equivalent to simultaneous
subexponential M and \(1+J_*\). For the site algorithm only
\(M,D_*\) need bounding. These criteria differ from the
[gap tail algorithm](rank-gap-queries.md), whose intervals start
after prefix coverage. A leaf may precede that coverage.

For instance if H is exponential along a subsequence then some
single vertex has both an exponentially long leaf interval and
a piece of linear width with an exponentially long cycle. Its
cut a is also linear, since the free gap has fewer than
\(\operatorname{Cat}(a)\) outputs by the
[closing bound](rank-prefix-duration.md#a-short-block-at-a-closing-cut).
The separate factor test still allows such a piece. We have no
uniform growth bound for M or the remaining piece costs.

## Recovering the pieces

The [implementation](rank_gap_tapes.py) adds at most \(2M\)
queries to the [indexed builder](rank-gap-extract.md). Compute
the lengths in increasing width by adding child lengths. Place
the sinks consecutively starting at output 1. In descending width
place each distinct child list once at the start of one of its
parents. Each vertex needs just one of the resulting starts.
Read that output and the last output of its block. A right cut
belongs to the contact union exactly when its last contact at
the latter output is at or after the start. Read each resulting
piece's normalized initial row from the first output. No age
or preceding-gap reconstruction is required.

For measurements a two-scan alternative obtains exactly the same
data. The fourth column counts distinct sample times after the
graph is available. The next is the largest bound using Catalan
numbers in place of cycle lengths. The last two columns describe
one piece attaining H.

| n | p | M | Samples | Catalan bound | H | Width | Leaf count |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 19 | 936 | 179 | 107 | 17 | 14 | 11 | 14 |
| 25 | 3753 | 239 | 151 | 428 | 120 | 9 | 428 |
| 31 | 115318 | 1785 | 1824 | 1430 | 428 | 15 | 428 |
| 35 | 201661 | 2538 | 2642 | 1838 | 470 | 15 | 470 |
| 50 | 439822 | 4862 | 5691 | 16796 | 1418 | 26 | 1418 |
| 69 | 1125011 | 8821 | 9866 | 366054 | 5686 | 30 | 5686 |

The [tests](rank_gap_tapes_tests.py) reproduce every row through
width 21 from the indexed construction, verify every occurrence
and its site cutoffs through width 22 and follow all endpoint
witnesses through width 17.

    python3 rank_gap_tapes.py 19 25 31 35 50 69
    python3 rank_gap_tapes.py --indexed 25
    python3 -m unittest rank_gap_tapes_tests
