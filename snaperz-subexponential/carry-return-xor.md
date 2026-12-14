# Phase diagrams with cancellation at equal times

Take the [translated union learner](carry-return-union.md). Allow
**any number of paths for one word** provided all have equal cost.
A word now has finite phase precisely when its number of paths
is odd. Thus each branch can take an exclusive or of translated
rows. Even multiplicities disappear, including on words with no
true phase.

The [algorithm](carry_return_xor.py) computes the packed period
and physical count in deterministic polynomial bit work in \(n\)
and the size \(D\) of the final diagram, including all restarts.
The default version therefore suffices if \(\log D=o(n)\).
This bound is open for packed inputs. The example below gives an
exponential separation from unambiguous diagrams on other lists.

## Cheapest vectors with one excluded label

Take vectors sorted in order of increasing price, with ties
broken consistently. Each vector also has a label in an arbitrary
set. Let the rank be \(r\). A sublist of size at most \(2r\)
retains a cheapest witness to
\[
             L(v)\ne0,\qquad \operatorname{label}(v)\ne b
\]
for **every** linear functional \(L\) and forbidden label \(b\).

Keep the greedy basis, and for each label occurring on it take
the greedy basis again after excluding that label. Each basis
retains a cheapest witness for its allowed list. A label absent
on the first basis needs no new vectors. If \(k_b\) vectors on
the first basis have label \(b\), all the other \(r-k_b\)
remain on the restricted basis, since each was independent of
even the full list of its predecessors. The restricted basis
therefore adds at most \(k_b\) new vectors. Summing proves the
bound.

## Comparing phases including their multiplicities

Check equal costs for paths spelling any common word by a
synchronized product of the graph with itself. For any pair
of nodes one can find the least and greatest cost differences
on common suffixes by reverse dynamic programming. At a first
divergence on a letter the differences must cancel the cost
difference on the two edges. If this fails, force that branch
as in the [unambiguous construction](carry-return-union.md).

For the first error, compare \(G\) to \(H\) as in that construction,
searching once in each direction and omitting the root output.
Source and target below denote the two graphs in the current
direction. Along a particular source path keep the vectors \(s,t\)
of path parities at **all** current nodes of the source and target,
respectively. These use the source word and its transformed word.
On each step their updates are linear over \(\mathbb F_2\).

* To find an odd source with even target, retain cheapest bases of
  \(s\otimes(1,t)\), grouping paths by source node, carrier and
  root bit. The final test is the linear readout of source parity
  times one plus target parity, meaning \(s_f(1+t_f)\) with \(f\)
  the respective final node.
* To find two odd words priced differently, follow a particular
  path in **both** graphs. Group additionally by target node and
  use \(s\otimes t\). The extra integer label is the price
  difference on the two chosen paths, including the fixed
  adjustment by one tick. For any fixed continuation the parity
  test \(s_f t_f\) is linear, and a mismatch excludes just one
  starting label, the negative of that continuation's difference.
  Use the preceding lemma at each layer.

In both searches the price minimized is that of the source path
plus its fixed adjustment. The carrier produces the same output
letters on the same further input, so any discarded witness with
a specified continuation has a retained witness of no greater
price using that continuation. Retaining actual paths suffices.
All paths for a word have the same price, so whenever both final
parities are odd any pair of paths gives the correct difference.
There is no bound required on the integer number of paths, and no
expanded time polynomials are used.

## Learning

Use the same canonical nodes, birth times, minimum suffix keys
and forced prefixes as in the union construction. A trial handles
the first error at time \(t\), prioritizing an excess entry over a
missing one at equal time.

1. For a true missing word insert as before. This can toggle an
   even number of paths to odd when the existing paths cost
   \(t\). If the existing paths have a different price, force
   the prefix through their first alias.
2. For a false prediction try to **cancel** it. Follow the
   canonical prefix to the first alias branch. If the remaining
   suffix is a known minimum key born strictly before \(t\),
   add the alias to that destination at total cost \(t\),
   provided this edge is new. Otherwise force the branch.

The new alias changes parity at the indicated word and time.
In fact all aliases have strictly positive translation relative
to the destination birth. A new edge at time \(t\) affects
nothing earlier, and at that time affects just the indicated
word, by the unique minimum suffix at its destination and the
unique cheapest path to its source.

For clarity, these minimum properties still hold when several
corrections share a time. At each time process the excesses
first. They use already existing branches, hence all new
cancellation edges out of existing nodes have positive cost.
Each removes just one excess at that time. The only possible
remaining correction at this time is the single true missing
word. Inserting it can create fresh nodes, with a unique
zero-cost continuation from each. Any copied destination is
from a previous time. Thus the same properties hold for the
next time. If a cost conflict appears anywhere the trial
restarts. An attempted alias for a missing word cannot duplicate
an existing edge. Such an edge, installed earlier, would already
give a path to this very suffix key at an earlier time.

Splitting also remains well defined. A path without any alias
uses a true insertion and its canonical edges allow no other
path for that word. It cannot be the wrongly priced path or
false prediction in either step. Every split names a prefix of
a true word. In particular a branch of aliases first appeared
by a genuine insertion before any cancellation there. Forcing
all ancestors again guarantees a canonical node in the final
diagram for each forced prefix.

## Why the final graph bounds all trials

Every canonical node was born at the first true occurrence of
its prefix, by the same unique-prefix argument as before.
At cut \(i\) let \(b_i\) be the number of different suffixes
seen at the first occurrences of prefixes. An unforced node
requires a new such key.

The lower bound \(b_i\le D_i\), where \(D_i\) is the final
width of level \(i\), needs a new proof in the presence of
cancellation. Over \(\mathbb F_2(z)\) form the prefix by suffix
matrix with entries \(z^{F(x)}\) and zeros for absent words.
Its rank is at most \(D_i\) by factoring through the nodes at
the cut, weighting each path by \(z\) to its price. Equal-priced
paths cancel in pairs. Conversely choose one row for each of
the \(b_i\) minimum suffixes and restrict to those columns.
Divide each row by its minimum monomial. The resulting polynomial
matrix is the identity at \(z=0\) up to reordering. Its determinant
is nonzero, proving the bound.

Thus the unforced nodes of any trial number at most \(D\), as
do the forced nodes. In particular, if the default trial needs
no split, it attains **the full formal rank at every cut**.
Both correction types insert new edges or force new prefixes,
so the polynomial trial bound follows. A tag with at most \(K\)
values per suffix costs an additional polynomial factor in \(K\)
and its computation cost.

At completion evaluate the root predecessor \(A^{-1}R_n\) in
the diagram. Its phase plus one gives the exact period even
though the diagram computes path counts only modulo two. For
\(n>1\) the parity of all paths ending with one gives the
[physical doubling bit](canonical-membership-counting.md) by
ordinary acyclic summation over \(\mathbb F_2\). This last step
recovers only the parity of visits.

## An exponential separation for a list of words

Take two bit strings \(x,y\) of length \(k\) and a bit \(b\).
Use blocks of \(2^{2k+1}\) entries each, in lexicographic
\((x,y,b)\) order, with time given by the index in the
concatenation. A word consists of a label followed by those
bits and one extra marker. Each label below is fresh. Unless
specified otherwise the marker is zero.

* The first block has a single label.
* For each \(j\) use one block with a main label on
  \(x_j=y_j=1\). On the other inputs split into the two
  cases \(x_j=0\) and \(x_j=1,y_j=0\), each with its own
  auxiliary label and unique nonzero marker.
* The next block has a main label on \(b=1\) and another
  auxiliary label with its own marker on \(b=0\).
* The last block has two labels according to
  \(b+\sum_j x_j y_j\bmod 2\).

The first blocks each use only a constant number of sets with
some bits fixed and all others free. The first occurrence of
each prefix sets the remaining free bits to zero. On a free
bit the one alternative reuses the zero child with the
corresponding binary time shift. With the above markers, two
such first endings agree only when the constraints on the
remaining bits agree. Indeed within a single label the fixed
bits are prescribed, and across main labels the only
restrictions are bits fixed at one. Thus all these blocks
together use \(O(k^2)\) nodes and insertions.

At the last block, one branch is the XOR of all main
restrictions and the other adds the unrestricted first block.
Copying each at its minimum suffix gives exactly the time
translation between blocks. At each such suffix the required
coefficient is toggled by one correction on each affected branch.
The copies start at distinct tuples. They use the all-zero
tuple, the tuple with just \(b=1\), or the one with just
\(x_j=y_j=1\). All coincident
paths for any word have the same price. Thus correcting the
two final rows requires only \(O(k)\) further insertions.
This describes the learner given first-error data for the
list, independently of any particular sweep.

In contrast, an unambiguous graph for this support has width
at least \(2^k-1\) at the cut after \(x\). Restrict to one
last-block label, fixed \(b=0\), and marker zero. The rational
support matrix \(B\) for the label of odd inner product obeys
\(J-2B=((-1)^{x\cdot y})_{x,y}\) with \(J\) all ones. The
right side has orthogonal nonzero rows, giving the lower bound
on the rank of \(B\). For any unambiguous graph the rational
support matrix factors through the nodes at the cut by ordinary
path counts. This separation concerns general lists of words.
Its extent for the physical orbit remains unknown.

Run `python3 -m unittest test_carry_return_xor`. The tests
cover the exclusion lemma, synchronized diagrams
with hidden cancellations, the marked blocks and physical
counts through width twelve. The default learner needs no
forced prefix at those widths. At width thirteen the first
trial requests a split at prefix \((4,0,0,0,2,0,3,0,0)\).
