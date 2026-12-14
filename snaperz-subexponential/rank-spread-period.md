# A common period on all the omitted suffixes of a cover tree

The [tree bound](rank-spread-tree.md) puts every omitted suffix
in an isolated strip. With a further selection one can give
**all those strips together** a common period subexponential in
the number of branching levels. This includes strips on different
branches. The tree height here tends to infinity and need not be
linear in the ambient width.

Use the collision pair or the three support bits, with the factor
ratio B and the same earliest occurrence convention as in the
tree bound.

**Theorem.** Suppose \(B\ge2^{\epsilon n}\) on a subsequence.
There are constants \(A,c>0\) depending only on \(\epsilon\).
At every sufficiently large width on that subsequence there is
a tree as in [the test](rank-spread-tree.md#a-test-with-one-size-parameter)
with R levels and the following additional properties.

* \(R\to\infty\), \(R=o(n)\), \(d=\lceil A R\rceil\).
  The enclosing interval I is the top node itself. Each
  exclusive part contains at least \(2^{cn}k\) fresh k-words.
* There is a **single** integer \(Q=2^{o(R)}\). For every node
  X and every exclusive part X, take the suffix of ranks of I
  outside the observed component of X. Throughout X its positions
  have a periodic extension with period Q.
* At the last level, the first outputs of the node intervals
  all agree modulo Q. So do their last outputs and the last
  outputs of their left exclusive parts, separately.

For instance, take any two last level nodes below the same
ancestor. At equal offsets from their splits, the entire suffix
omitted at that ancestor has identical positions in the two
histories. This holds for as long as both samples are in the
ancestor. The projected rows of the two terminal components
remain distinct throughout the two node intervals.

Even within **every residue modulo Q** on each exclusive part,
there are \(2^{\Omega(n)}(k+Q)\) fresh words of length \(k+Q\)
starting in that residue and wholly contained there. Indeed
remove the first and last Q possible starts of fresh k-words.
Move each remaining start back by less than Q to the required
residue and extend to length \(k+Q\). Extension preserves
freshness and each new start has at most Q preimages. This
uses \(\log_2 Q=o(n)\).

Consequently one could prove subexponential growth by showing
that on all such trees with arbitrarily many levels and bounded
d/R, any common period must have logarithm at least a positive
fraction of the number of levels. The fraction may depend on
the bound on d/R. Whether such a restriction holds on the packed
lap is open.

## Choosing a block of levels

Start with the tree produced by the [local assertion](rank-spread-tree.md#a-test-with-one-size-parameter)
at \(d_0=\lfloor\epsilon n/16\rfloor\). It has \(H\ge c_0 n\)
levels. All exclusive parts have count at least \(2^{d_0}k\).
Within a node both width losses and both rounded logarithm
losses to its exclusive parts are at most a constant e. Use
base-two logarithms throughout.

From level i to level \(i+1\) record a cost \(z_i\) equal to
the sum of the four decreases for the **node intervals**.
The data agree throughout a level, so these costs are common
to all paths. They are nonnegative and
\[
                        \sum_i z_i\le4d_0\le D H
\]
for a constant \(D\ge1\). We claim there is a consecutive
block of m levels with \(m\to\infty,\ m\le\sqrt H\), such that
on its internal transitions
\[
 \sum z_i\le4D m,\qquad
 \sum_{z_i>K} z_i=o(m),\qquad
 K=\lfloor(\log m)/4\rfloor .                               \tag{1}
\]

To prove this fix an integer r. Choose r integers \(m_j\ge r\)
growing so rapidly that the ranges
\[
        \big(\lfloor(\log m_j)/4\rfloor,\,4D m_j\big]
\]
are disjoint. For all sufficiently large H they are available
with \(m_j\le\sqrt H\). In at least one of the ranges the sum
of all costs having values in it is at most \(D H/r\).
Put \(m=m_j\) for this range. Weight each cost in the range by
\(1+r\), keeping all other weights one. The total weighted cost
is at most \(2D H\). Divide the levels into disjoint blocks of m,
discarding the remainder. There are at least \(H/(2m)\) blocks.
Some block has internal weighted cost at most \(4D m\). None
of its costs can exceed \(4D m\), so the sum above K there is
at most \(4D m/r\). Let r increase sufficiently slowly with H
to obtain (1). This argument does not guarantee m at any one
prescribed growing scale.

## Fixing the larger strips along paths

Below any one node on the first level of this block, keep all
m levels. For each edge from a node X to its child Y, the ranks
of X omitted on Y lie in at most \(z_i\) sites and number at
most \(z_i\). They evolve in isolation over Y. The left
separating site stays empty and the right exterior of X stays
empty. As in [the strip bound](rank-spread-pairs.md#the-local-test),
their history has a repeating extension of period at most
\(4^{z_i}\). Its initial row fixes this period. Zero cost or
an empty strip needs only period one.

For each path to the last level record the initial row of every
strip from a transition with \(z_i>K\), using the first output
of its child. The rank and site ranges are already fixed by
the levels. By stars and bars there are at most
\[
                   \prod_{z_i>K}4^{z_i}=2^{o(m)}
\]
different records. Keep the paths of one most frequent record.
For these paths use the common multiple
\[
              Q=(4^K)!\prod_{z_i>K} P_i ,
\]
where \(P_i\) is the recorded strip's period. The small strips
all have periods dividing the factorial. This includes strips
from any node to either of its exclusive parts since eventually
\(K\ge e\). By (1),
\[
            \log Q\le 2K4^K+2\sum_{z_i>K} z_i=o(m).
\]
Along a retained path every earlier strip continues its
periodic motion on every later interval. Thus the concatenation
of all the strips omitted between **any two** nodes of the path
has period Q over the lower node. This also applies if we stop
at an exclusive part of the lower node.

Pigeonhole the three indicated residues of each retained
terminal modulo Q. At least \(2^{m-1-o(m)}\) terminals survive.

## Retaining many binary splits

Label the m levels by their indices alone. As in the
[profile count](rank-spread-tree.md#synchronizing-the-levels),
the number of realizable sequences of levels for a binary
subtree ending at surviving terminals equals the number of
those terminals. Give a discarded terminal the empty set of
profiles. At an internal node take the union of the child sets
and prefix their intersection by the current level index.

A sequence has to end at level m. There are at most
\(\sum_{i\le m/4}\binom{m-1}{i}\) sequences with at most
\(m/4\) branching levels. This is at most
\(3^{m/4}(4/3)^{m-1}\), by the binomial theorem, and hence is
too small. Retain a realization with \(R\ge m/4\) levels.
The original level agreements and distinct projected rows
persist. The new top is on all the retained paths, so the
same Q works relative to this top.

Relative to that top, losses in either width or either rounded
logarithm are at most \(4D m+e\) even for exclusive parts.
Allow one extra bit to pass from rounded to exact ratios.
Choose a fixed A large enough that \(A R\ge 4D m+e+1\).
The count and length requirements at the top follow from
\(R=o(n)\) and the original exponential count everywhere.
This proves the theorem.

## A three-level tree with a nonempty omitted suffix

The [checker](rank-spread-example.py) gives \(R_4\ge3\) for the
two collision bits at width 37. Use site 20, k equal to 32,
zero overlap and half-open intervals with the first output
indexed zero. Take \([85000,122900)\) with 12721 fresh words
as the top node. Split it at 105000. The exclusive counts are
6726 and 5976. Both sides use all 37 ranks and all 37 sites.

The two rows below give the two children. In each row use
the first and last endpoints for the node and split at the
middle endpoint. Use the resulting two parts in full as the
last level nodes, splitting them at the second and fourth
endpoints respectively.

| Child | Five endpoints | Count | Counts in its four final parts |
|---|---|---:|---|
| Left | 90100, 92600, 95000, 98800, 102800 | 5046 | 1251, 1255, 1246, 1230 |
| Right | 109800, 112900, 116900, 120500, 122900 | 4760 | 1212, 1147, 1164, 1202 |

Every interval below the top split, starting with the two
children, uses ranks 1 through 34 and sites 0 through 32.
All rows projected onto these ranks in the two children are
distinct. The last three particles have period five on each
child and all listed endpoints agree modulo five. Thus small
trees satisfying the common period and terminal congruences
can occur even with a nontrivial strip.

    python3 rank-spread-example.py
