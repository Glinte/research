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

The [finite check](test_rank_mask_snapshots.py) tests both
inequalities on all pairs of binary words of common length
up to six for \(3k\) up to that length.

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

## A sharp fraction of binary linear observations

Let X be a periodic word in \(\mathbb F_2^s\), \(s\ge1\).
For a uniform vector r including zero take
\(H_r=E(r\cdot X)\). If more than three quarters of the r
satisfy \(H_r\le Q\), then for an absolute constant C
\[
                            E(X)\le (C Q)^{C s}.                \tag{3}
\]
In particular
\[
             \log_2(2E(X))
                 \le O(s)\,\mathbb E_r\log_2(2H_r).            \tag{4}
\]
Apply (3) at eight times the mean on the log scale.

Indeed let G be the set of good r. Fix r in G. The set
\(G\cap(r+G)\) has more than \(2^{s-1}\) elements, so it
spans the entire space. Fix any basis from that intersection.
For each basis vector a, the three forms indexed by r, a
and \(r+a\) are all good. The joint score of the first
two is \(O(Q^3)\) by the
[first disagreement bound](rank-block-breaks.md#counting-first-disagreements).
Any change affects at least two of the three bits and any
two recover the third. Repeated forms or a zero cause no
problem, since in those cases the joint score is at most Q.

Apply (1) with all forms from G as vertices, keeping at
a center r only its chosen basis, omitting r itself if
present in that basis. Those readings including the center
determine X pointwise. Summing over at most \(2^s\) centers
bounds the score by \(3\cdot2^s Q\,O(Q^3)^s\), as claimed.
The basis is allowed to depend on the center. There is no
need for all pairwise sums within a single basis to be good.

The strict fraction is necessary for arbitrary words even
at \(s=2\). Use two binary pulse trains with one pulse per
period of lengths m and \(m+1\). Each has score at most two,
as a factor shorter than its period has at most one pulse.
Three of the four forms therefore have score at most two.
The joint word has \(m(m+1)\) different length-\((m+1)\)
factors, since the two pulse positions determine both
starting residues and the periods are coprime. Its score
is at least m.

## Exactly which lists of binary probes work?

For a finite nonempty list R of binary linear forms on s-bit
letters, the exact condition for a bound in terms of just
the **individual** probe scores and s is
\[
  \text{for all nonzero }u,v,\quad
          \text{some }r\in R\text{ has }r\cdot u=r\cdot v=1.   \tag{5}
\]
Indeed (5) is equivalent to saying that for every nonzero
u the rows detecting u span the whole dual space. Choose
a basis \(B_u\) of those rows and put \(H_r=E(r\cdot X)\).
Then
\[
 E(X)\le 1+\sum_{u\ne0}\ \prod_{r\in B_u}36 H_r^2.            \tag{6}
\]

To prove it, count children of branching length-k factors
of X, including the empty factor. For each child compare
a witness with one for a sibling. Let u be the difference
of their two next letters. Every row of \(B_u\) gives a
branching binary k-prefix, with at most \(18H_r^2\) choices
by the [special factor bound](rank-block-breaks.md#how-many-words-can-branch-at-a-given-length).
There are at most twice as many choices with the next
bit included. Those extended factors determine the entire
child by the basis property. Bound the increment in the
factor count by the resulting number of children and sum
from length zero. This proves (6).

For necessity, if distinct nonzero u,v escape (5), take
the two coprime pulse trains above and multiply them by u
and v respectively before adding over the field. Each probe
reads at most one train, and the vector still determines both.
If an invisible nonzero u is available instead, multiply u
by the periodic concatenation of all binary words of length
m. Its score is at least \(2^m/m\), while all probes are
constant.

If every pair in (5) has a fraction at least \(\delta>0\)
of simultaneous hits, discard rows whose \(\log_2(2H_r)\)
is more than \(2/\delta\) times the mean. At least one hit
for each pair remains, so (6) proves
\[
               \log_2(2E(X))
                  =O\left((s/\delta)\mathbb E_{r\in R}
                                   \log_2(2H_r)\right).
\]
In particular the [list of only \(128s\) forms](rank-mask-lag-probes.md#a-short-list-independent-of-the-lap)
suffices for (4).

The factor s in (4) cannot in general be removed. Read all
s-bit integers in order cyclically, so the vector score is
\(2^s\) already at length one. Every binary linear projection
has score at most eight. For \(1\le k\le 2^s\) take the
smallest power of two \(h\ge k\). All aligned h-blocks of
the projection agree up to complementation since only the
high bits of the integer vary from one block to another.
Thus specifying an offset and two complement choices covers
all k-factors in at most \(4h\le 8k\) ways.
