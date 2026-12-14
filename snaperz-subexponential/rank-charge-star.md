# Combining pair observations with cost per neighbor

Let a finite collection of periodic words on the same integer
clock label the vertices of a graph. Use cyclic factor score
\(E(X)=\max_{k\ge1}N(X,k)/k\), where N counts distinct words of
length k. The alphabet and graph size may vary. Write
\(F_{vw}=E(X_v,X_w)\) for an edge.

**Theorem.** For every k, assign each start t to a vertex v.
Among starts assigned to v, the number of different k-words
on v and all its neighbors together is at most
\[
             3k E(X_v)\prod_{w\sim v}4F_{vw}.                 \tag{1}
\]
The same bound works if we keep only a prescribed subset of
the neighbors and take the product just on that subset.
The assignment works for every choice of edges on the given
vertex set. It uses no pair scores.

In particular, suppose the readings in every closed neighborhood
on \([-a,k+a)\) determine a target k-word up to C possibilities.
Then
\[
             E(Y)\le 3C(1+2a)
                    \sum_v E(X_v)\prod_{w\sim v}4F_{vw}.       \tag{2}
\]
Apply (1) with length \(k+2a\) to the starts shifted back by a.
This replaces the product over the entire graph in the
[neighborhood bound](rank-mask-bidirectional.md#a-bound-using-neighborhoods-in-a-graph).
For a complete bipartite graph on two sets of b vertices,
the exponent of a common bound on the pair scores drops
from \(b^2+b\) to \(b+1\). This matters for
[measurements spaced far apart in time](rank-block-snapshots.md).

## One neighbor costs at most four times the pair score

Take any two words X and Z on this clock. Fix the X block
of length \(3k\) at some starts, and let p be its least
period, possibly \(3k\). Keep only starts where the Z block
of the same length has least period at most p. The number d
of different such Z blocks is at most \(4E(X,Z)\).

If \(p>k\), take one occurrence per Z block. Extend each
pair block to length \(4k\) with \(j=0,\ldots,k-1\) letters
added on the left and the rest on the right. All \(kd\)
words are distinct. At different offsets equality would
give the fixed X block a positive period less than k
by overlap. At equal offsets it would repeat the Z block.

If \(p\le k\), take instead the pair factors of length \(2p\)
starting at offsets \(0,\ldots,p-1\) **inside** each chosen
block. The X factors at different offsets are distinct,
since a primitive p-block has distinct cyclic rotations.
For a fixed offset the Z factors are also distinct. Indeed
two Z blocks with periods \(q,q'\le p\) agreeing there agree
everywhere. Extend both periodically. Within the agreement
of length \(2p\), comparing at distance \(q'\) shows the
first extension has period \(q'\) on at least q consecutive
comparisons, hence everywhere by its period q. The extensions
now agree on a full common period. Thus
\(pd\le N((X,Z),2p)\le 2pE(X,Z)\).

This argument controls entire \(3k\)-blocks, including
their margins. It avoids any loss for the choice of the
neighbor's period.

## Choosing the center

At each start use the blocks on \([-k,2k)\). Assign it
to a vertex v with largest least period, breaking ties in a
fixed order. There are at most \(3k E(X_v)\) choices for
the center block. Given it, the preceding bound applies
to each other vertex separately. Multiplying over the
requested neighbors proves (1).

Two consequences apply also to arbitrary words on a common
periodic clock.

* If the full tuple is required, each vertex can be used
  as center with every other vertex as its neighbor. A
  uniform bound H on all pair scores bounds the joint
  score of b words by \(3bH(4H)^{b-1}\) for \(b\ge2\).
* At a fixed start, the entire ordering by local periods
  can be used. For any rooted tree directed from higher
  to lower in that ordering, the number of joint words
  **among starts with that tree** is bounded by the root
  factor count times the product of \(4F_{vw}\) over its
  tree edges. Expose one child at a time, keeping the
  full \(3k\)-block of every exposed vertex. If many
  trees are used their bounds must be summed.
