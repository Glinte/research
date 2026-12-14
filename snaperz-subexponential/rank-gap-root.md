# The packed period is a path count on the root alphabet

The [marked prefix word](rank-gap-word.md) at the root has an
exact counting graph. Its vertices and edges involve only prefixes
of the **original** packed orbit. Each output corresponds to one
path. In particular one can test for subexponential ordinary period
using just the root alphabet and how often several cuts have long
waits in increasing order. The graph also separates its size from
the number of paths it represents.

The [reference implementation](rank_gap_root.py) scans a literal
lap. The [indexed builder](rank-gap-extract.md) finds the graph
with polynomially many queries per vertex. The cost of the index
and growth of the graph remain open. The
[chronological construction](rank-gap-leaves.md) also preserves
the order of the ticks.

## Keep the cut which supplied a letter

Use ordinary outputs \(1,\ldots,p\) with all cuts in contact at zero.
Assume \(n\ge2\). For any contact at cut a at time t let r be
the preceding contact there. On \((r,t]\) let b be the first cut
never in contact, using \(b=n\) if none. When \(a<b\) record an
event of type
\[
                  (a,y),\qquad y=(P_1(t),\ldots,P_b(t)).
\]
Call b its width. This keeps all candidates of the root word
before choosing the widest. The contact at a is the last required
one, so y is a prefix of that tick's letter. There is one event
at cut one on every tick since the second particle stays within
one of the first.

For each event of width \(b<n\), its **parent** is the event at
the next contact u of cut b. It exists since the return is packed.
Indeed the preceding contact s of b satisfies \(s\le r\), and
every cut below b meets on \((r,t]\). Thus b qualifies on
\((s,u]\). Both event time and width increase strictly, while the
witnessing interval can only expand.

Make a graph of types, directing edges from child to parent.
Discard vertices unreachable by directed paths from cut-one types.
Let M be the remaining number of vertices. For the root alphabet
size \(\sigma\) one has
\[
                  M\le (n-1)J_0\le (n-1)^2\sigma .
\]
Full-width vertices are precisely the sinks. A sink has exactly
one occurrence, by first return. It is important to keep the cut
in the vertex even when several cut choices give the same row.

**Theorem.** The number of directed paths from cut-one vertices to
the sinks, including paths of length zero, equals p.

## All incoming edges can be read on one isolated cycle

Fix a parent \((b,z)\) occurring at u. Recover the previous contact
s at cut b by iterating the isolated inverse on z. Through s
inclusive the reconstructed positions agree with the packed orbit
by [inverse recovery](rank-gap-descent.md#a-closing-row-recovers-the-preceding-gap).
In particular no unobserved right extension enters the following
rule.

For \(s<t<u\) consider the contacts at \(a<b\) with a previous
contact r **at or after s**. Include the event at t precisely if
every cut below b meets on \((r,t]\). These are exactly the children
of this occurrence. The test makes b the first untouched cut, and
its next contact is u. Conversely a child has width b and must
pass every part of the test. The restriction on r matters when
the gap at a began before the gap at b.

All children have distinct types. To see this, particle \(b+1\)
stays at q on the free outputs. The first b particles evolve by
their isolated sweep through the close, when particle b reaches
\(q-1\) for the first time since s. A repeated b-particle row
strictly inside the gap would force an earlier occurrence of
the closing row. Different cuts on the same tick distinguish
their types directly.

Consequently **every occurrence** of a parent type has precisely
one child of each incoming type. This still holds after restricting
to vertices reachable from cut one, a condition on types. Starting
from the unique occurrence of a sink, any path ending there lifts
uniquely to actual events by following children backwards. In the
other direction each event has a unique path to its sink. The
cut-one events now give the theorem.

Equivalently set \(N(v)=1\) at sinks and otherwise use
\[
                  N(v)=\sum_{v\to w}N(w).
\]
This counts occurrences of v. Sum over cut-one vertices to get p.
All these counts are bounded by p, so arithmetic uses \(O(n)\)-bit
integers. The local rule gives a way to expand a supplied list
of **all** full-width types by descending in width. The indexed
builder finds these types and skips long inverse sweeps by
searching for increases in the oldest contact time.

## A linear representation of all edge sets

The sets of incoming neighbors form a **laminar family**. Two
of these sets are disjoint or one contains the other. Indeed,
if they share a child, both parents use the same cut b and
their preceding b-gaps share a projected b-particle row. Each
gap is a whole excursion of the autonomous b-particle orbit
below the fixed right position minus one. The two excursions
are therefore [nested on that orbit](rank-prefix-excursions.md#why-entire-lists-can-be-erased).
The smaller excursion's entire child list survives in the larger.
The preceding contact of each indicated cut is still available
there, including a contact at the row just before the smaller
excursion. Pruning to reachable vertices preserves inclusion.

Consequently one may represent the edges with \(O(M)\) pointers.
Identify equal nonempty sets, adjoin all singleton sets of child
vertices, and store the forest of inclusions. Every internal set
has at least two immediate descendants. Each parent vertex points
to its incoming set or to the empty set. To evaluate the recurrence
in descending width, add each known parent count to its indicated
set. At each new width distribute accumulated values down its
inclusion trees by addition, obtaining N at their singleton leaves.
Sets at different child widths are disjoint, so every tree is
processed once. This gives linear arithmetic work on the compressed
graph if supplied.

## When many paths force many simultaneous waits

For each output t and each cut a let \(\tau_a(t)\) be its first
contact time at or after t. It exists by the packed return.
For \(k\ge1\) discard cuts with \(\tau_a(t)<t+k\). Among the
remaining cuts in rank order let \(L_k(t)\) be the length of a
longest strictly increasing subsequence of their times. Let
\(\overline L_k\) be its average over outputs. Then
\[
             \log p\le\log k+(1+\overline L_k)\log M.          \tag{1}
\]
One can replace the average by the simpler upper bound
\[
            \frac1p\sum_{\text{all genuine gaps }I}
                         (|I|-k+1)_+ .
\]
This counts all cuts surviving the discard, without testing their
order.

Indeed take the path of the cut-one event at t. Each edge has a
cut b given by the child width. Its parent time is exactly
\(\tau_b(t)\), since the child's witnessing interval contains t
and cut b stays free from there to the parent. These times increase
in rank order. Retain the suffix of the path starting at the last
event with time below \(t+k\), including that event. This uses
at most \(1+L_k(t)\) vertices. Record also the offset of this
event from t, one of k possibilities. The suffix identifies an
actual occurrence by the unique backwards lift, so the data recover
t. These codes are prefix-free because the suffix ends at a sink.
Assign weight \(1/k\) to each offset and split weight equally
among all M symbols per digit. The sum of code weights is at most
one. Applying the arithmetic-geometric mean inequality to the p
weights gives (1).

Thus a subexponential k with
\((1+\overline L_k)\log(n\sigma)=o(n)\) suffices for
subexponential counting from n by direct sweeps, including the
midpoint bit. This test needs no alphabet estimates in genuine
gaps. Conversely with a small root alphabet, exponential period
forces frequent long waits even after throwing away an arbitrary
subexponential duration. No general estimate of this frequency
is known.

### A weighted version

For every nonsink v set \(B(v)\) equal to its outdegree. One has
\[
 p\le\sum_{\text{cut-one }v}
      \max_{\text{paths from }v}\prod_{\text{nonsinks }w
                                       \text{ on the path}} B(w).
\]
This follows immediately from the recurrence for N. In particular
long chains of forced transitions can cost one. In (1) one can
also replace the last term by \(\log M\) plus the average over t
of the sum of \(\log B\) along the retained suffix, excluding the
sink. In the weight proof split only the initial vertex into M
choices and subsequent vertices among the legal parents.

## Literal measurements

The scanner keeps the productive children waiting at each width.
On the next contact at that width the whole list becomes the
incoming edges of the new event. For each type it checks that
all occurrences give exactly the same list and checks N against
direct counts. Here depth is the maximum path length, with no
discard. The product bound is the displayed sum in the weighted
version.

| n | p | Starts | M | Edges | Sinks | Depth | Product bound |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 19 | 936 | 113 | 179 | 460 | 29 | 4 | 5236 |
| 25 | 3753 | 147 | 239 | 992 | 51 | 5 | 33169 |
| 31 | 115318 | 528 | 1785 | 21183 | 408 | 7 | 40931833 |
| 35 | 201661 | 665 | 2538 | 30805 | 355 | 8 | 367028868 |
| 50 | 439822 | 973 | 4862 | 67573 | 182 | 8 | 3535095664 |
| 69 | 1125011 | 1621 | 8821 | 116128 | 86 | 11 | 20584520167 |

At width 69 just 101 paths use all eleven edges. The
[tests](rank_gap_root_tests.py) check all event types, including
unreachable ones, against isolated backwards scans through width
21. They also compare depth histograms and the pruning rule with
an independent construction by next-contact searches.

    python3 rank_gap_root.py --depths 19 25 31 35 50 69
    python3 -m unittest rank_gap_root_tests rank_gap_word_tests
