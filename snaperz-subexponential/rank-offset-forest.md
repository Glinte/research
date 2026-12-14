# The same two displaced patterns throughout a forest of particle interactions

Suppose the single-edge ratios E grow subexponentially but the
pair ratio D is exponential along a subsequence of packed laps.
The [offset bound](rank-offset-drops.md) then forces many
different alignments of two fixed words. We can demand that
those **same two words** appear on both sides of every split
in a [tree of particle covers](rank-spread-tree.md), and even
in exponentially many disjoint trees with matching suffixes.

The result concerns the cost bound for the [two-edge
counter](rank-local-pairs.md). It does not assert that the
hypothetical separation occurs. Local column constraints alone
[allow a separation](rank-single-reflect-obstruction.md).

## Statement

Take \(D\ge2^{\epsilon n}\) and \(\log_2 E=o(n)\) on the
subsequence, for a fixed \(\epsilon>0\). There are constants
\(c,\delta>0\) such that at every sufficiently large such width
one can fix the following data.

* One site j, one dyadic \(m\ge 2^{cn}\), and two length-\(2m\)
  words X and Y in its left and right collision masks, as in the
  [visible-drop test](rank-offset-drops.md#what-to-count). Fix
  one visible drop in the middle interval of Y.
* A list of at least \(2^{cn}\) different offsets \(d=y-x\),
  with one actual occurrence of X at x and Y at y per offset.
  Both coordinates use the inverse lap from the root. All the
  offsets lie in **one interval of length \(m2^{-cn}\)**.
  All x agree modulo a common M, and so do all y, where
  \[
               M\ge2^{cn},\qquad \lfloor\sqrt n\rfloor!\mid M .
  \]
* Within distance \(\lfloor\delta n\rfloor\) of j the occupancy
  row is identical across the list at the start of X, and
  separately at its last tick. The same holds at the two ends of
  Y and at the fixed visible drop. In particular these five
  observations each agree on a shrinking neighborhood for the
  next \(\lfloor\delta n\rfloor\) inverse steps, by the
  [radius-one update](local-history.md#1-enough-local-information).

There is one tree with \(\Omega(n)\) levels as in
[the tree test](rank-spread-tree.md#a-test-with-one-size-parameter),
using a restricted count of length-\(4m\) first occurrences
defined below. Each node has a left and right cover with the same
site and rank ranges as the node. **Every exclusive part** of
every node contains both complete words of at least \(2^{cn}\)
listed occurrences. In particular disjoint parts use disjoint
sets of offsets. Read intervals in ordinary output order as in
the tree test, reversing the inverse histories when locating them.

Inside this tree there are \(2^{\Omega(n)}\) disjoint subtrees of
\(\Theta(\log n)\) consecutive levels apiece with these properties.

1. At each level the common ranges, rounded lengths and rounded
   counts and the distinctness of the projected rows hold across
   the **whole forest**. The overlap length at every split is
   bounded by a constant depending only on \(\epsilon\).
2. In each node or exclusive part, all particles of its subtree
   root outside the part's observed component lie in the last
   \((\log_2 n)/4\) sites of the root. Their combined row
   has a periodic extension with period dividing M.
3. At corresponding nodes of different trees these omitted
   particles have the **same row at every listed X start**
   in the node. This agreement also holds separately in the
   left and right exclusive parts. The first and last times of
   corresponding intervals agree modulo \(\lfloor\sqrt n\rfloor!\).

In particular, at one specified terminal part across the forest
the suffix evolutions agree when aligned at any of the chosen X
starts. Meanwhile all observed prefix rows in those terminal
parts are distinct.

## Choosing the offsets and the first occurrences

By the [bound with visible drops](rank-offset-drops.md), one
pair of words gives at least \(2^{\epsilon n/2}\) offsets for
large n. Work at that one site and use **the earliest occurrence
in ordinary output order of the two words at each offset**.
In these coordinates the reversed X and Y start at u and
\(u-d\), since ordinary outputs 1 through p read inverse times
\(p-1\) through zero. The choice minimizes u. Both middle
m-words have least period greater than \(m/8\), so distinct
selected u are separated by more than \(m/8\). Indeed the
same u cannot give two offsets, by the period of the other
word. Discard starts within \(4m\) of the boundaries, costing
only a constant number.

For every remaining u use the \(k=4m\) words starting at
\(u-i\), with
\[
             \lfloor m/32\rfloor\le i\le2\lfloor m/32\rfloor .
\]
Each contains both complete patterns. These words are distinct
over all choices of d and i. Equality fixes i by the short
displacement between two possible copies of the middle of X,
then fixes d by the middle of Y. Each is a first occurrence
at j. Any earlier copy would put both patterns at this same
offset earlier, contradicting minimality of u. Being first at
the chosen site suffices in every projected-row comparison.

Set \(a=\epsilon/100\) and
\[
               M=2^{\lfloor an\rfloor}\lfloor\sqrt n\rfloor! .
\]
Pigeonhole the two start residues modulo M and the bin of d
in a partition of the possible offsets into intervals of
length \(m2^{-an}\). This costs at most \(2^{3an+o(n)}\)
choices. Fix also the five partial occupancy rows in the
statement. For a neighborhood of b sites there are at most
\(\binom{n+b}{b}\) possible rows there, by total mass. For
\(b\le2\delta n+1\), choose \(\delta>0\) so small that the
fifth power of this binomial is at most \(2^{an}\) for large
n, using \(\binom{n+b}b\le(e(n+b)/b)^b\).
At least \(2^{\epsilon n/3}\) offsets remain. Keep the entire
family of k-words per retained offset. Each contributes
\(\Theta(k)\) selected starts.

## Building the tree using just these occurrences

Use only the selected k-words for C, counting a start in an
interval only if the entire k-word fits. On the whole lap this
gives \(C\ge 2^{\eta n}k\) with \(\eta=\epsilon/4\) for large n.
Choose a fixed integer \(q>16/\eta\) and
\(d_0=\lfloor\eta n/16\rfloor\). The k here is already dyadic
and exponential in n. In the
[tree optimization](rank-spread-tree.md#reusing-the-same-optimization-on-both-branches)
the initial maximum of \(C/S^{1/q}\) is at least
\(2^{(\eta-4/q)n}k\) since \(S\le 2^{4n}\). In particular
the maximizing interval has count at least \(2^{4d_0}k\).

The rest of the tree proof applies without selecting additional
words. To spell out the uses of the count, the split lemma needs
at most one chosen start per time, nonconstant observations and
the ability to read them on the component visiting j. All hold
for these k-words. The first period restriction and the
[projected row argument](rank-spread-tree.md#synchronizing-the-levels)
need only that reproducing any chosen k-word **at j** earlier
in the lap is impossible. The common left endpoint in the
compared intervals puts the reproduced observation at exactly
that site. The profile construction then gives \(\Omega(n)\)
levels, with count at least \(2^{3d_0}k\) in each exclusive
part. Since one offset contributes at most k starts, the
assertion about offsets follows. Decrease c as needed to
satisfy all the bounds simultaneously.

## Keeping many copies of a block of levels

There are \(R=\Omega(n)\) synchronized levels. The right
rank and right site are nonincreasing down the levels, with
combined loss at most \(2d_0\). The loss from each node to
either exclusive part is bounded by a fixed constant from
the split lemma. Partition the second half of the levels into
disjoint blocks of \(r=\lfloor b\log_2 n\rfloor\) consecutive
levels, ignoring a final partial block. For fixed small b,
some block has combined loss at most \(A r\) on its internal
transitions, with A depending only on \(\epsilon\). Choose
\(0<b<1/4\) so small that, even including the extra constant
for an exclusive part, the loss from the block top is at most
\((\log_2 n)/4\) for large n.

Each of the exponentially many nodes at the block top now roots
a disjoint tree of those r levels. On any node or exclusive
part inside one such tree the omitted ranks evolve autonomously
on at most \((\log_2 n)/4\) sites with at most that many
particles. Indeed the active component has empty exterior sites,
and the root's right exterior remains empty. The
[isolated strip bound](rank-spread-pairs.md#the-local-test)
gives a period at most \(4^{(\log_2 n)/4}=\sqrt n\). It
therefore divides \(P=\lfloor\sqrt n\rfloor!\). The chosen X
starts agree modulo P in ordinary output order too. Within one
such interval the omitted row is thus fixed at all chosen X
starts it contains.

Color each tree by the following data for **every** node and
each of its two exclusive parts, keeping their binary addresses.

* The first and last output indices modulo P.
* The omitted row at a chosen X start inside the interval.

There is always such a start by the counts. The ranges agree
by level, so the row takes \(O(\log n)\) bits by the same
state bound. The entire color takes
\[
          O(2^r(\log n+\log P))
                 = O(n^{b+1/2}\log n)=o(n)
\]
bits. A largest color class still contains exponentially many
trees. The autonomous strip motion and the equal phases give
the asserted agreement. All distinctness properties on the
larger tree persist after selection.

This leaves two separate possibilities for exponential cost
on the collision route. An individual edge can already have
exponential factor ratio. Otherwise the forest above is
necessary on a subsequence with exponential pair ratio. It is
open whether packed dynamics admits either possibility.

## If a single edge already has exponential complexity

The forest conclusion has a companion on this branch too.
If \(E\ge2^{\epsilon n}\) on a subsequence, use **one binary
edge** throughout. At a common dyadic k, choose distinct
nonconstant k-words on that edge and their first occurrences
in ordinary order. One can require

* all starts congruent modulo the same M as above,
* identical partial occupancy rows within distance
  \(\lfloor\delta n\rfloor\) of the observed site at the first
  tick and separately at the last tick, and
* the same initial and final \(\lfloor\delta n\rfloor\) collision
  bits in all these words.

There is again a tree of linear height and a forest with
properties 1 through 3, using these word starts in place of X
starts. Every exclusive part has at least \(2^{cn}k\) chosen
starts. Here the words must be distinct, and there is no
requirement about relative offsets on different edges.

Indeed at a maximizing length l we have
\(2^l\ge 2^{\epsilon n}l\) since the alphabet is binary.
Extend one occurrence per distinct word to the next dyadic k,
losing fewer than k starts and two constant words. Use the
ordinary order for counting, which just reverses the full
inverse word. Choose the first occurrence of each extended
word at the same site. The residue and two partial rows cost
at most \(2^{2an+o(n)}\) choices with the previous constants.
The initial and final bit strings cost at most \(2^{2\delta n}\).
Take \(\delta<a\), decreasing it if necessary. After pigeonholing,
the initial count still exceeds \(2^{\eta n}k\).
The tree proof works unchanged. A nonconstant collision bit
forces the observed site to be visited, and the isolated
component sees that bit using zero on its exterior.

Thus **both branches force matching suffixes throughout an
exponential number of disjoint trees**, with different types
of fresh observations. These necessary conditions leave the
growth estimates open.
