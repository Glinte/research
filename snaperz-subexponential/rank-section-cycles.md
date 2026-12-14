# Fresh two-sided cycles across packed widths

Use the [section excess words](rank-section-filters.md) \(C_m\) at
widths \(17\le m\le n\). Pool their cyclic factors without width
labels. For each word z, including the empty word, use a bipartite
graph with one edge \((a,b)\) whenever \(azb\) occurs. Vertices are
left and right letters, with the two copies kept distinct.

Insert the distinct edges in order of **first width**, breaking
ties arbitrarily. Charge one to m when a new edge at m joins
vertices already connected by a path. Write \(r_m\) for the total
charge at width m, summed over all z of **all lengths**. It counts
a new possibility for two simultaneous neighbors when both
one-sided extensions have already been seen. The counts are
independent of the tie order since the uncharged edges form
a spanning forest after each width.

**Theorem.** For \(G_n=\max_{17\le m\le n}g(C_m)\), with g the
nonwrapping factor ratio,
\[
 G_n\le n-16+\sum_{m=17}^n r_m,\qquad
 \sum_{m=17}^n r_m=O(n^3 G_n^2).                              \tag{1}
\]
Every charged extended word at m crosses a cut of the
[section filter](rank-section-filters.md#filtering-and-decoding)
at that width, as specified below. Thus a subexponential bound on
the number of new cycle closures per width is equivalent to a
subexponential packed head score. One-sided branching can recur
over arbitrarily many lengths without contributing to this test.

## A bound for arbitrary collections of periodic words

Pool the factors of any nonempty finite collection of periodic
words of periods at most P. Write \(N(k)\) for their number at
length k, \(N(0)=1\) and \(E=\max_{k\ge1} N(k)/k\). Let \(R(j)\)
be the sum of graph cycle ranks at length j and \(R=\sum_j R(j)\).
Only incident vertices count. We prove
\[
  E\le N(1)+R,\qquad
  \sum_{8k\le j<16k}R(j)=O\big((N(60k)/k)^2\big),\qquad
  R=O\big(E^2\log(2P)\big).                                   \tag{2}
\]
The middle bound holds for every positive integer k.

For the first bound sum edges minus vertices plus components.
There are \(N(j+2)\) edges and \(2N(j+1)\) vertices. Every
j-word contributes at least one component. Hence
\[
       N(j+2)-2N(j+1)+N(j)\le R(j).
\]
Telescope twice. For the last bound, two occurrences agreeing
on \(P^2\) symbols agree forever since the product of their
periods is a common period. Hence there are only \(O(\log(2P))\)
dyadic batches. Lengths zero through seven cost at most
\(\sum_{j=0}^7 N(j+2)\).

### Covering the starts of a batch

Use the [shift cover](rank-charge-pairs.md#a-small-cover-of-pair-factors)
on length-\(60k\) windows indexed by \([-20k,40k)\). Connect
consecutive windows in any of the words, ignoring direction.
Discard components of fewer than k vertices. Every occurrence
in such a component belongs to a word of period less than k.
Indeed the full orbit stays in that component. Its number of
distinct factors is
nondecreasing with length, starts at one at length zero and
is less than k at length \(60k\). Two consecutive counts agree,
so at that earlier length all extensions are unique. The orbit
of these shorter windows is a cycle with fewer than k states.

In the remaining components choose a maximal set of vertices
at pairwise distance greater than \(2k\). Their radius-k balls
are disjoint with at least k vertices each. Overlapping the
windows along a path to a chosen vertex embeds the central
\([-10k,30k)\) of every window in a chosen one, with a shift
between \(-2k\) and \(2k\). Split these shifts into at most
five bins of k consecutive integers and move the origin to
the lower end of each bin. This gives
\(O(N(60k)/k)\) reference words. Every required occurrence of
\(azb\), with the origin at the start of z, is read in one
reference word at offset \(0\le o<k\), including both neighbors.
In particular its copy of z contains the fixed interval
\(I=[k,8k)\) in reference coordinates.

### Short periods

Suppose the least period p of z is at most \(2k\). Its two
periodic continuation letters are uniquely defined. Edges using
at least one such continuation form a forest, since they are
contained in the union of a left star and a right star.
Charge the rank to edges breaking periodicity at **both** ends.

On every copy of z the restriction to I has least period p.
Indeed any interval of length at least \(2p\) contains enough
of the primitive p-block to distinguish all its rotations.
A smaller period there would equate two such rotations. This
also shows that an occurrence from a discarded word of period
less than k cannot break at either end. Its own primitive
period agrees with that of z.

In a reference word the least period on I therefore gives p.
Extend this periodic pattern maximally both ways from I. A
double break fixes exactly this whole interval as z and fixes
both outside letters. Each reference word pays for at most
one such edge across the entire batch.

### Long periods

Suppose z has least period greater than \(2k\). Each edge on
a cycle has another edge on the cycle differing at both ends.
Represent the two occurrences in an ordered pair of reference
words X and Y. Neither can have come from a discarded component.
The shift s aligning X to Y is the difference of the two start
offsets. For a fixed s the match of X and shifted Y containing
I extends maximally in both directions up to the two differing
neighbors. This determines z and the charged edge.

There are at most **two** such shifts per ordered pair. If
two distinct shifts occur, take p to be their positive
difference, so \(p<2k\). Both align all of \(X[I]\), giving
period p on I by overlap. All the shifted intervals \(I+s\)
in Y carry copies of this same p-periodic word. They overlap
in at least p symbols and thus belong to a single maximal
p-periodic interval in Y. Similarly fix the maximal p-periodic
interval in X containing I.

For any of the shifts, z itself fails to have period p.
Consequently in at least one direction the common match
continues **past** a boundary of the periodic interval.
On that side the two periodic intervals must end at aligned
positions. Otherwise the first deviation from the common
periodic pattern would already be a mismatch. Alignment of
the left ends fixes one possible shift, and alignment of the
right ends fixes one more. This bounds all cycle edges in
this case by twice the square of the cover size and proves (2).

## Where a first width can pay

Apply (2) to the packed words. Here \(P\le4^n\),
\(N(1)=n-16\) by the root excesses, and
\(G_n\le E\le(n-16)(G_n+1)\) by the wrap bound. This proves
(1). The same general argument applies to other periodic
observations with small alphabets, including single mask words.

At a charge \(azb\) of width m, the new root letter \(m-16\)
cannot occur inside z. It appears once in \(C_m\) and nowhere
earlier, so such a z would have a unique pair of neighbors.
Nor can it be a neighbor on the cycle, since that vertex would
have degree one. Thus every new occurrence lies linearly
between two roots.

Cut the nonroot word into the two forced margins and the
filtered middle, trimming any overlap as in the filter decoder.
For each emitted piece of the middle, cut immediately before
and after its center if present. All resulting pieces are
singletons or substrings of earlier section words and their
reversals. Reversals occur at the same earlier width by
[packed reflection](rank-section-restarts.md#from-nested-intervals-to-the-spacings).
Since \(azb\) has length at least two and is new, **every**
occurrence at m crosses at least one of these cuts. This uses
the strict decrease of width in the dictionary theorem.

## Multiplicity at the new width

Sort all rotations of widths 17 through m by their infinite
continuations. They are distinct because the maximum identifies
the width and occurs once per lap. Label each rotation by the
letter immediately **before** its start. Let \(D_m\) count just
the rotations of width m with a predecessor or successor in this
order having a different label. If \(J_m=|C_m|\), then
\[
                        r_m\le(1+\log_2 J_m)D_m.                \tag{3}
\]
This test uses a single ordered list at m. The multiplicity
allows all context lengths at once.

For each z and label a such that \(az\) first appears at m,
insert first an edge \((a,b)\) maximizing the number of
occurrences of \(azb\) at m. It cannot be charged because the
left vertex is new. Insert the remaining edges arbitrarily.
For any charged edge the rotations beginning with \(zb\) form
an interval containing both label a and another label, by the
cycle. Every rotation in this interval with label a has width
m since \(azb\) is new. At a color change we can therefore
assign the charge to one of the \(D_m\) rotations with label a.

Fix an assigned rotation. The words \(azb\) read from its
preceding letter are nested prefixes. There is at most one
length where \(az\) occurred earlier but \(azb\) did not.
Whenever \(az\) itself is new, the assigned next letter b
has at most half the occurrences of \(az\) within this width,
since another child was inserted first with at least as many.
Along the nested prefixes this can happen at most
\(\log_2 J_m\) times, proving (3).

The [literal counter](rank_section_cycles.py) pools widths
17 through 41. It finds 108 new cycles at width 31, 346 at
37, 592 at 39 and 305 at 41. The [checks](rank_section_cycles_tests.py)
compare with independent component counts and test the cut
condition. Bounding the growth of these counts on genuine
packed laps remains open.
