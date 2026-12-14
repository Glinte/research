# Checking two compressed masks against a common word

The inputs are two straight-line grammars for \((S,A)\) and
\((S,B)\) of the same length N. S is a word over any finite
alphabet and A and B are bits. The goal is to check that no
position has both marks. The [procedure](rank_alignment.py)
can certify this without constructing a grammar for the joint
word. The [particle counter](rank-separation.md) uses it on
independently predicted position histories.

For an integer \(L\ge1\), put an undirected edge between
distinct indices i and j if the two S neighborhoods of radius
\(L|i-j|\) are present in full and equal, including both endpoints.
Call the marks **separated at scale L** if no connected component
contains both kinds. An isolated position with both marks violates
this condition too.

**Theorem.** There is a deterministic check costing polynomial
bit work in L, the grammar sizes and \(\log(2+N)\). Success
certifies equal S words and no simultaneous marks. Equal S words
with marks separated at scale L always pass. A rejection can be
inconclusive. On a single position the check is exact.

In particular the test handles nearby shifts in regions where
S repeats a short pattern. The size of an interval on which one
can move by a succession of such shifts can be much larger than
the length of the neighborhoods at the individual steps.

## Intervals and bins

Index from zero and use half-open intervals except for centered
neighborhoods. First check equality of the S projections and
return early if the sets of symbols bearing the two marks are
disjoint. Bisect a power of two covering the input and ignore
empty parts. Check singletons literally. For a block of length k
with at least \(40Lk\) letters on both sides, use the following
procedure instead of ordinary bisection. Only \(O(L)\) boundary
blocks per level need ordinary bisection.

A recursive call compares two possibly different windows of length
k, one in each input, with those margins available. The outer
call starts with the same window on both sides. On each side
descend to the lowest grammar node containing the window with
both margins. Measure the window start inside that rule. Round
it down to a multiple of k, obtaining the start of a bin of
length \(2k\) that includes the original window. For \(k=1\)
use length one, without any rounding.

Cache by k, the two rules and the two rounded starts a and b.
In either grammar, the window with its margins straddles the
chosen rule's seam, so that rule admits only \(O(L)\) rounded
starts. All subsequent operations within the bin are independent
of the occurrence of the rule. Use a depth-first traversal and
stop on the first failure. Reaching a cached key again implies
its earlier check succeeded, since widths decrease strictly
during descent.

Write w for the bin length. Discard the pair if the sets of S
symbols bearing the respective marks inside these bins are
disjoint. Otherwise put \(r=32Lk\) and search for the inclusive
S neighborhood of radius r about a in the other rule, with its
center anywhere from \(b-w+1\) through \(b+w-1\).
Discard the pair if no match exists. This is a
[short-window pattern search](local_history_words.py), since
the range of starts is shorter than the pattern. All the
requested letters remain inside the chosen rules by the
\(40Lk\) margins.

If the pair survives at \(k=1\), report failure. Otherwise
split each bin into four windows of length \(k/2\), and
recursively compare **all sixteen** pairs. The child calls have
at least \(40Lk-k\) letters on each side inside their rules,
enough for the new margins. Success on every remaining call
finishes the test.

## Why an actual overlap cannot be skipped

In the two occurrences being compared, a simultaneous mark
belongs to both bins. In occurrence coordinates for the whole
input, the distance between the bin starts is at most \(w-1\).
The neighborhood search therefore admits the original alignment.
The same marked index is still present in at least one pair of
child windows. This argument also applies with caching. By
induction on width, a successful key precludes an overlap for
**every** occurrence with that key and equal S projections.
This proves soundness.

## What a failed descent implies

Follow a failed path down from one outer block, using actual
coordinates on the input. Let the final two marked positions
be t on the first side and u on the second. For each width k on
the path choose any successful search match and let \(d_k\) be
its center in the second word minus the bin start a in the
first, both measured from the beginning of their words.
In particular \(d_1=u-t\).

At this level the leaf positions relative to their bin starts
are both in \([-k,3k]\). Indeed they start within bins of
length at most \(2k\), and all further enlargements on either
side add less than \(k/2+k/4+\cdots=k\). It follows that
\[
 |d_k-(u-t)|\le 6k .
\]
Moreover the neighborhoods of t and \(t+d_k\) agree to radius
\(32Lk-3k\), by restricting the match originally centered at a.

For successive levels,
\[
                 |d_{2k}-d_k|\le18k.
\]
Thus \(t+d_{2k}\) and \(t+d_k\) are identical or connected
by an edge. Both agree with t over the necessary neighborhood.
The same argument connects t itself to the first such position,
since the outer bins started from one common window of length k
and \(|d_k|\le 4k\) there. The path ends at u. Hence any failure
after the equality check puts an A and a B in the same component,
proving the sufficient condition. The argument does not require
enumerating all matching shifts.

## Cost and scope

With \(g_1,g_2\) grammar rules the number of cached keys is
\(O(g_1g_2L^2\log(2+N))\). Each generates at most sixteen calls.
Projection, slicing, sets of marked symbols and the short searches
take polynomial time. In particular binning uses the **original**
rules, without recursively putting newly sliced rules in the
bin index. Letter bit sizes are included in grammar costs.

Separate compressed inputs can have a large joint word even
at scale one. Here is an example where **both marks use the
same symbol**. For \(q=2^b\ge8\), take \(2q(q+1)\) copies of the
following block, of length \(2q\).
\[
                     1\,0^{q-1}\,11\,0^{q-2}
\]
Put A at index \(q/2\) of each block numbered zero modulo q.
Put B at index \(3q/2\) of each block numbered zero modulo
\(q+1\). Each separate input takes \(O(b)\) grammar rules
by doubling.

Scale two suffices. Identical neighborhoods of radius \(2d\)
at distance d either have the same phase in the block or their
centers lie in the same zero run. In fact, if the closed segment
between centers touches a one, its entire one run and both
flanking zeros are seen at both locations for \(d\ge2\).
A one run is uniquely located by its length modulo the block.
At \(d=1\) equality cannot extend across a one, since a
constant stretch of six ones is impossible. Thus no edge joins
the two kinds of zero run, even by way of a one.

In contrast, length-\(4q(q+1)\) factors record both pulse phases
even in the single word \(1-A-B\). Partition the zeros of a
factor by their offsets modulo \(2q\). There are two classes,
each with at least two zeros. The respective spacings \(2q^2\)
and \(2q(q+1)\) identify which mark produced each class and so
give the starting offset modulo both spacings. Their least common
multiple is \(2q^2(q+1)\). The first that many starting positions
therefore give distinct factors, a ratio at least \(q/2\) and an
exponential grammar lower bound even for this one bit.
The example concerns compressed masks, without any claim of
an embedding in a packed trajectory.

Run `python3 -m unittest test_rank_alignment` for literal component
checks, an inconclusive rejection, overlapping marks, unequal
symbols and compressed inputs.
