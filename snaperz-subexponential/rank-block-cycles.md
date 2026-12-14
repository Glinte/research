# An additive bound from the cycles of an extension graph

The [path estimate](rank-block-paths.md) propagates the
complexity of a prefix mass through an interval by multiplying
it by a power of the ordinary interval score. Here the incoming
score has **coefficient one**. The extra term counts independent
cycles in small graphs of possible next letters. Both the block
totals and the graphs are measured in just one time direction.

## The graph at a boundary

Use the packed lap with cyclic indexing. For a history X let
\(N_X(k)\) count its distinct cyclic k-factors, let
\(e(X)=\max_{k\ge1} N_X(k)/k\), and set
\(B_X(d)=N_X(d+1)-N_X(d)\) with \(N_X(0)=1\).

Fix a block \([l,r)\) and choose a direction across it. Going
right, use the mass \(A=P_l\) before l and the total
\(U=P_r-P_l\), both in inverse time starting at the root.
Going left, use \(A=P_r\) and the same total, both in ordinary
time. Let \(Y=(A,U)\). This contains the same information as
\((P_l,P_r)\), and reversing the word preserves its factor counts.
Put \(E=e(U)\) and \(H=N_A(n+1)\).

For each d-word z in A make a bipartite graph.

* Its left vertices are d-words u in U observed alongside z.
* Its right vertices are the possible next letters a of A
  following z.
* Join u to a when some occurrence of the pair \((z,u)\)
  has a as its next A letter.

Count only vertices that occur, and use one edge per pair.
For this graph subtract the number of vertices from the number
of edges and add the number of connected components. This is
the number of edges outside a spanning forest. Let \(R(d)\)
be the sum of these numbers over z. For instance, two different
u admitting the same two next letters at z already give a
cycle. Longer cycles count too.

**Theorem.** For every \(k\ge1\),
\[
 N_Y(k)\le N_A(k)+O\big(k(n+1)H E^3\big)
                    +\sum_{n+1\le d<k}R(d).                 \tag{1}
\]
The constant is absolute. The cycle count excludes arbitrary
choices that occur only once or admit only one continuation
at that boundary. In particular a graph can have a separate
vertex for every u and cost nothing in (1).

## Why a forest costs nothing

At depth d let \(C(d)\) be the sum over z of the number of
components minus one in its graph. For every edge count the
number of possible next U letters minus one. Call the sum
of these counts \(Q(d)\). Then
\[
           B_Y(d)=B_A(d)+R(d)-C(d)+Q(d).                    \tag{2}
\]
Indeed \(N_Y(d)\) counts left vertices, \(N_A(d+1)\)
counts right vertices and \(N_Y(d+1)\) counts edges plus
\(Q(d)\). There are \(N_A(d)\) graphs.

For \(d\ge n+1\) consider an edge with a choice of next U
letters. Two witnesses agree on A through d and on U through
\(d-1\). Use V as in the
[oriented threshold tests](rank-block-breaks.md#orienting-the-block).
In inverse time \(V(q)=U(-q)\), and in ordinary time
\(V(q)=U(n-q)\). The two V readings agree on \([n,d)\)
by the first test, and must disagree somewhere in
\([d,d+n]\) by the second. Consequently the following choices
suffice for any child of this edge.

1. Choose U through d. Its length-d prefix has more than one
   possible next letter, giving at most \(2B_U(d)\) choices.
2. Choose V on \([n,d+n]\). Some prefix of this word of length
   between \(d-n\) and d has more than one next letter.
   Using the last such prefix gives at most
   \(2\sum_{s=d-n}^d B_V(s)\) choices, as in the
   [branch count](rank-block-breaks.md#counting-first-disagreements).
3. Choose A on \([0,n]\) in H ways. Start the
   [replay](rank-block-breaks.md#recovering-the-chosen-endpoint)
   at n. The supplied V word covers all required indices and
   the replay gives A through d.

Thus \(Q(d)\le 4H B_U(d)\sum_{s=d-n}^d B_V(s)\).
The [uniform bound](rank-block-breaks.md#how-many-words-can-branch-at-a-given-length)
\(B_V(s)\le18E^2\) and telescoping the U increments give
the middle term of (1). For \(k\le n+1\) use
\(N_Y(k)\le H k E\). This handles the starting depth too.
Sum (2), dropping the nonpositive term, to prove (1).

## Counting with arbitrarily many blocks

Take a partition into consecutive blocks of maximum width
\(b=o(n)\). Suppose that the largest individual **ordinary**
score E is \(\exp(o(n))\). Use the forward spatial direction
on every block, with \(R_I\) its cycle count. A sufficient
additional condition for subexponential counting is
\[
     \max_{I,k\ge1}\frac{1}{k}\sum_{n+1\le d<k}R_I(d)
                             \le \exp(o(n)).                 \tag{3}
\]
Indeed the [neighboring block argument](rank-block-anchor.md)
gives \(H\le\exp(o(n))\) uniformly at every partition cut.
For each k start with \(N_{P_0}(k)=1\). Apply (1) successively,
using \(N_{P_r}(k)\le N_Y(k)\). Only n additive errors can
accumulate. Hence each block has joint boundary score
\(\exp(o(n))\). The [site counter](local-history.md) needs just
one starting row cost \(\binom{n+b}b\) for any specified site.

One may instead start at n and walk left. More generally **for
each k separately** take a path from either exterior to an
endpoint of each block, followed by that block. Use the same
estimate with the appropriate orientations and cycle costs
on these paths. A simple path uses at most n edges before the
final step. It suffices that the sum of the cycle counts up to
depth \(k-1\) along each chosen path, including the final step,
be at most \(k\exp(o(n))\) uniformly. Additional edges between
partition cuts are allowed if their total scores obey the
same bound on E.

## What many cycles require

At fixed d and z a left vertex of degree at least two comes
from two witnesses with different next A letters. Either u
has two possible next letters itself, or choose two witnesses
agreeing on U through d. In the latter case V on \([n,d+n]\)
has a branching prefix as in step 2 above. Indeed A would
otherwise agree at d by restarting replay at \(d-1\).
Given z and this V word, the threshold tests give u after
its first n letters. Thus all left vertices of degree at
least two can be specified, **given z**, from one common
list of size at most
\[
             18E^2 + 36(n+1) E^2\, nE .                    \tag{4}
\]
The list contains the special U words or the pairs of a V
word and an initial U word. It is independent of z. Each
vertex has degree at most \(n+1\).

In particular, suppose E is subexponential but the site score
is exponential along a subsequence. With the partition above,
(3) must fail. At some block and some one depth d the graphs
have exponentially many independent cycles. By (4) and the
degree bound, exponentially many **different z** have a cycle.
In each such graph take two different left vertices on a cycle
and two different neighbors of each. We can keep the same two
list entries and the same two pairs of next letters for
exponentially many z, by pigeonholing. The two pairs need
not be equal. This describes one specific obstruction to a
bound using only the maximum ordinary score. It remains open
whether the packed laps admit it.

## Measurement

The [scanner](rank_block_cycles.py) checks (2) at every depth
until the joint histories have unique continuation. It uses
the actual lap and is only a diagnostic. At width 21 on
\([7,14)\) it finds the following counts, including short depths
that (1) can ignore.

| Starting cut | Sum of cycle counts | Last depth with a cycle |
|---|---:|---:|
| 7 | 65 | 13 |
| 14 | 167 | 45 |

The [tests](test_rank_block_cycles.py) compare the counts to
literal cyclic factor sets through width 12 and check the
disagreement of V for the extra children on each edge. The
samples do not give an asymptotic estimate.

    python3 rank_block_cycles.py 21 7 14
    python3 rank_block_cycles.py 21 7 14 --reverse
    python3 -m unittest test_rank_block_cycles
