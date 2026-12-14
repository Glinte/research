# A chronological grammar on the productive root events

The [root path count](rank-gap-root.md) has an ordering that
recovers the original output times. Each productive event covers
a **consecutive interval** of cut-one leaves. The event type
determines both ends of that interval relative to the event's tick.
The leaves can be strictly earlier than the event even at the
right endpoint.

Write M for the number of productive types. Their ordered graph
gives a binary concatenation grammar with at most \(3M\) joins
for the head, or for the entire instantaneous first component at
every output. The same grammar also encodes a stronger word R
which determines the first component of **every** window from a
widest letter. Write K for the number of distinct R letters.
For \(n\ge2\),
\[
        K\le M\le(n-1)K,\qquad
        M\le(n-1)J_0,\qquad J_0\le(n-1)^2 K.                \tag{1}
\]
Here \(J_0\) counts all distinct [prefix endpoints](rank-prefix-reach.md),
including endpoints discarded by pruning. Thus the growth of
the productive graph is equivalent up to polynomials to that
of the entire root prefix set.

## Order the ties from larger to smaller cut

Use the ordinary packed outputs \(1,\ldots,p\). Each productive
event has a cut a, a row y of width b greater than a, a time t
and a preceding contact r at a. Its witness is \((r,t]\).
All cuts below b meet in that interval, and b, if present, stays
free. Every event has a unique parent at the next contact of b
unless \(b=n\). Witnesses expand up the tree.

Give each rank \(1,\ldots,n\) a queue. Rank n holds the sinks
and never drains. At output t append the new leaf t at rank one.
Process ranks \(n-1,\ldots,1\) in that order. On a contact at
cut a, move its whole nonempty queue to
the back of the queue of the resulting width b. This makes one
event, with children given by the list moved, or a leaf in the
cut-one case. Each arrival to a has already seen every cut below
a meet after the preceding contact at a. Thus a nonempty queue
always gives a qualifying event on its contact. A destination
above a cannot itself contact on this output.

**Order invariant.** Reading the queues in descending rank,
oldest arrival first within each, gives the leaves \(1,\ldots,t\)
in order.

Indeed immediately before the moves the previous contact times
on occupied queues decrease strictly with rank. If \(a<c<n\)
are occupied, the arrival waiting at c saw a meet strictly after
the last contact at c. Consider their destinations, allowing that
they stay put. If c stays then a cannot pass it, since c has
had no contact since the previous contact at a. If both move, the
destination of c is the first cut unseen on the longer interval,
so is at least the destination of a. A stationary a cannot pass
c either. Equal destinations receive the larger rank first,
preserving order in every case. The new leaf was inserted at
the end of the flattened list, proving the invariant.

Consequently each collected list forms a single interval of leaves.
The children of every vertex and the list of sinks are ordered by
increasing event time, breaking ties by **decreasing contact cut**.
The order is independent of occurrence by the
[isolated child rule](rank-gap-root.md#all-incoming-edges-can-be-read-on-one-isolated-cycle).
Within a child list, equal rows are exactly ties since the left
prefix has distinct rows in one free excursion. Equal sink rows
are ties by first return. This lets the [implementation](rank_gap_leaves.py)
reverse the tie groups in the original scanner's insertion order.

## Last leaves and their ages

For each leaf i let \(R_i\) be the highest event whose last leaf
is i. The events ending there are precisely this vertex followed
downwards by successive last children to the cut-one event.
Every vertex occurs on such a chain and its length is at most
\(n-1\). This gives \(K\le M\le(n-1)K\). The cut-one type
reached by the chain gives the instantaneous first component at i,
including the whole head pile. Thus each is a letter map on R.

For any productive type \((a,y)\), the difference between its event
time and its last leaf is fixed. For \(a=1\) it is zero. Otherwise
undo the isolated sweep on y back to the preceding contact at a.
The [child rule](rank-gap-root.md#all-incoming-edges-can-be-read-on-one-isolated-cycle)
supplies the **relative times** of the children on this interval.
The same rule applies recursively to each child, with strictly
smaller width. Discard subtrees having no cut-one events. All
remaining leaves have fixed offsets from this occurrence. The
first leaf can also be found by subtracting the number of descendant
leaves minus one from the last leaf's time. These arguments
establish determinacy. Computing the relative times by long inverse
sweeps can be expensive.

At width 13 the event at output 46 on cut 12 follows the previous
contact at 39. Its entire productive leaf interval is the singleton
43. Substituting either the full free gap or its last output would
put this leaf at the wrong place.

## Sharing ordered lists in linear size

The [laminar incoming sets](rank-gap-root.md#a-linear-representation-of-all-edge-sets)
are actually **contiguous sublists** in the indicated order.
Consider two parents at the same cut b with a common child.
Their projected excursions of the first b particles are nested.
On the larger one let s be the tick immediately before the smaller
excursion. All children of the smaller one occur on the larger one.
An extra child strictly within its time span would need a preceding
contact at its own cut a strictly before s. But at the first
smaller child, every cut below b has met since s. Thus no such
extra can occur later. At the same tick an extra must come first,
since a smaller previous-contact time among nonempty queues means
a larger rank. This proves contiguity, including ties.

For a vertex v take the word of its descendant leaves, temporarily
treating v as the root. A leaf writes its own type. At each internal
vertex concatenate the child words in order and replace the final
letter by v. Concatenate the sink words without replacement.
This constructs R. Keep every concatenation together with a second
version omitting its last letter. A binary combination of two
nonempty words takes at most two joins, since the shorter version
uses the second word without its last letter. Replacing the final
letter then takes at most one more join and leaves that shorter
version unchanged.

The inclusion forest of nonempty child lists, with singletons
adjoined, has one leaf per nonsink. If there are m nonsinks, all
list concatenations together require at most m binary combinations
by assembling each list from its maximal proper sublists in order.
The final sink sequence costs at most \(M-m\) more combinations.
The replacements cost at most M joins. This proves the \(3M\)
bound, given the ordered graph. The Python construction takes
explicit lists and shares their expansions. One can use the
[indexed construction](rank_gap_extract.py) from n alone, with
its cost for the underlying time index.

    from rank_gap_extract import packed
    from rank_gap_leaves import Grammar, ordered
    n = 25
    answer, graph, work = packed(n)
    grammar = Grammar(*ordered(graph.children(), n, graph.sinks))

## The widest label protects the entire factor

Fix a factor of R on leaves \([s,t]\), and a widest label in it,
of width w at leaf i with event time u. Its witness contains i.
If \(w<n\) then **cut w stays free on every output in \([s,t]\)**.

First suppose w meets between s and i. Then all cuts through w
meet on \([s,u]\), using the event witness for the earlier cuts
if it begins at or after s. If the witness began before s, its
free exterior would already exclude the proposed contact.
Follow the path from leaf s until its first event of width greater
than w. It reaches that width by u. Indeed each still required
parent is at a cut free from s through the current event, and
that cut must meet by u. The last leaf of this wider event lies
at or after s and strictly before i. Otherwise it would contain
i, whose path reaches width w at u and cannot have reached a
greater width earlier or on that same tick. The last leaf would
therefore have a wider label inside the factor, a contradiction.

Any contact at w after i and through t must come after u. The
first such contact is the parent of the chosen event. Its last
leaf lies between i and that contact, again forcing a wider label.

Subtract the intrinsic age from u to obtain i. Equivalently, given
only the label, run backwards through its age to recover the
prefix row at i. By the free exterior this row specifies all first
w positions on the factor by ordinary and inverse sweeps. This
recovers every first component there. For any prefix endpoint of
width b take its witness as the factor. Necessarily \(b\le w\).
Give the label, b and one cut below b that first meets at the final
output of the witness. Starting on i and including that output, the
first such contact locates the endpoint. Read the b positions there.
This proves the last inequality of (1). The other inequality
\(M\le(n-1)J_0\) counts the possible cut choices on each row.

## Replaying the labels themselves

In fact R can be read on the isolated orbit of its widest label,
aligned at the leaf by its age. To see the effect of replacing
the full orbit by its first w particles at some output j, compare
the paths of leaves j and \(j+1\). Use ordinary integer times even
when the orbits repeat. For the last packed leaf the next leaf
starts a new lap, sharing no events with that last leaf.

For any leaf h the path of events **at cuts strictly below w**
uses only the nearest contacts on either side of h at those cuts,
including h. Start with cut one at h and interval \([h,h]\).
Scan the later cuts below w in order. If a cut is free throughout
the current interval, the next event is at its next contact.
Extend the interval to end there and start just after its previous
contact. Previously passed cuts stay covered. This is precisely
the parent rule and gives each event's cut and time.

At h equal to j all these nearest contacts agree on the two
orbits. When the cut is free one can search forward and backward
by evolving only its left prefix until its final position reaches
the stationary right position minus one. The
[inverse at a free output](rank-gap-descent.md#a-closing-row-recovers-the-preceding-gap)
includes the preceding contact. The same holds for \(h=j+1\).
The one-step update may differ at particle w, but only when
that particle is tied with its updated predecessor and would be
blocked by the next particle. In that case cut \(w-1\) makes
contact either way. All shorter prefixes update identically.

Now let j lie in the factor above. The highest event on its
path absent from the following leaf's path is exactly its R
label, by contiguity. Its cut is below w because its width is
at most w. Comparing the two truncated paths therefore locates
it on the isolated orbit as well. Its width is the next cut on
the path of j, using w when the truncated path ends. Its row is
obtained by sweeping that prefix from j to the event, throughout
which its own exterior is free. This proves exact replay.
Every internal cut meets somewhere on the chosen isolated orbit
by the widest event's witness.

Thus a k-factor of R is specified by one widest letter and its
offset, so its [factor ratio](rank-gap-word.md) equals K. The
age-shifted prefix row at the leaf could itself replace the label.
It recovers the label by this same comparison at a single leaf,
and hence has the same alphabet size.

## Contracting to K vertices

There is an exact graph directly on the letters of R. At each
occurrence of a letter of width less than n, give it one outgoing
edge to the **first strictly wider letter to its right**. Identify
equal letters and keep just one copy of each directed edge.
Full-width letters are sinks. With every vertex allowed as a
starting point, the number of paths to sinks is p.

To prove this, contract every last-child edge in the original
occurrence forest. There is now one vertex per leaf, labelled by
its highest event R. The parent of an occurrence i of width b
is obtained by taking the last leaf j of its original parent.
It satisfies \(j>i\), since the top of a contracted chain cannot
be a last child, and the label at j has width greater than b.
All the original parent's children have width b. Any label
strictly between i and j is on or below one of these children,
so has width at most b. This proves the claimed edge rule.

The ordered children of an R letter v are obtained by walking
its last-child chain from the top, taking all but the last child
at each step in order. Thus the list depends only on v. Within
a step the children have distinct types by the original graph
theorem. Between steps their widths strictly decrease. Hence
each incoming neighbor in the identified graph occurs exactly
once per occurrence of v. Each full-width type occurs just once.
The [unique lift](rank-gap-root.md#all-incoming-edges-can-be-read-on-one-isolated-cycle)
therefore applies again, now giving one path for every occurrence
of **any** R letter.

The only data needed to build these edges from a word are its
letter names and their widths. This works even on a supplied
concatenation grammar for R with g reachable rules, using
\(O(g(n+K))\) table entries and operations on names and widths.
Keep two summaries for a segment.

* For each width give the first strictly wider symbol, if any.
* Keep the set of letters having an occurrence still unmatched
  at the right edge of the segment.

In a join, every unmatched left letter of width b receives its
edge to the right segment's first symbol wider than b, if present.
Otherwise keep it unmatched along with the right segment's own
set. Combine the first-symbol tables by taking the left entry
when present. Each inserted edge is an actual first-wider pair
and every pair is found at the join separating its endpoints.
This construction converts between supplied representations.
It leaves open how to find the letter names efficiently from n.

## Checks

The [tests](rank_gap_leaves_tests.py) check the order after every
tick, contiguous list sharing, the grammar, leaf ages, head
projection and contracted paths through width 21. They check
the free exterior and isolated replay on factors through width
14. These measurements use a literal lap for the input graph.

| n | p | M | Binary joins | K | Contracted edges |
|---:|---:|---:|---:|---:|---:|
| 19 | 936 | 179 | 258 | 163 | 394 |
| 25 | 3753 | 239 | 356 | 217 | 900 |
| 31 | 115318 | 1785 | 3171 | 1418 | 19946 |
| 35 | 201661 | 2538 | 4538 | 1960 | 29259 |
| 50 | 439822 | 4862 | 9742 | 3783 | 64952 |
| 69 | 1125011 | 8821 | 17146 | 6517 | 110767 |

    python3 rank_gap_leaves.py 19 25 31 35 50 69
    python3 -m unittest rank_gap_leaves_tests rank_gap_root_tests
