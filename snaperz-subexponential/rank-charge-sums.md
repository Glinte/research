# One arbitrary reversible comparison per pair of charges

Read inverse time on the packed lap at width n. On transition t
record \(u_i=b-h\) at a birth of size h on receiving site
\(1\le i<n\), where b counts the left collisions in that episode.
Record zero otherwise. For each unordered pair \(i<j\) use one
fixed reading
\[
                        W_{ij}(t)=f_{ij}(u_i(t),u_j(t)).
\]
Require only that knowing the letter of either input and the
output determines the other input. The tables can differ on every
edge, even in how they encode the same site's charges.

Let g be the maximum distinct nonwrapping k-factor count divided
by k over positive k, with minimum one. Write E for the cyclic
version, so \(g\le E\le g+1\).

**Theorem.** A sufficient condition for deterministic counting
in subexponential bit work from n alone is
\[
                 \mathbb E_{i<j}\log g(W_{ij})=o(n).             \tag{1}
\]
The expectation is uniform on unordered pairs. Examples include
the **ordinary sum** \(u_i+u_j\), its residue modulo \(2n+1\),
or even the lowest score among all Latin squares of order
\(2n+1\) chosen independently for each pair. The counter uses
none of the tables. The growth estimate remains open.

In fact for every integer \(16\le m\le n/32\) set
\[
          L_m=\sum_{\substack{1\le i<j<n\\j-i\ge m}}\log E(W_{ij}).
\]
For \(D=\max_{0\le h<n} E(x_h)\) on the physical piles we have
\[
          \boxed{\quad\log D=O\left(m\log(2n/m)+L_m/m^2\right).\quad}  \tag{2}
\]
Thus every comparison at distance less than m can be dropped.

The [difference test](rank-charge-differences.md) uses a common
group law to combine three comparisons. That proof gives a
different sparse set of distances. Here we instead use two pairs
of adjacent sites near the head. Forward prediction within a
short prefix restricts which letters can change at a branch,
and recovers the one history that the changing readings can miss.
For [arbitrary words](rank-sum-words.md) all pair sums can have
bounded scores while **every single input** has exponential score,
even with no adjacent nonzero letters and bounded partial sums.

## Seven sites, two absent comparisons

Take distinct receiving sites
\[
               a,\ a+1,\ b,\ b+1,\ c,\ i,\ j,
               \qquad a+1<b,\quad b+1<c.
\]
Use all comparisons on them except the two edges
\(\{a,a+1\},\{b,b+1\}\). Write H for the largest cyclic score
of the nineteen readings used. Then
\[
             E(u_i,u_j)\le O\left((n+1)
                  \binom{n+c+1}{c+1} H^{12}\right).            \tag{3}
\]
The same bound holds for the full seven-charge tuple U.

Group the starting ticks by the initial adjusted prefix
\(v=(x_0,\ldots,x_{c-1},y_c)\). Here \(y_c\) counts the remaining
left collisions in the present episode, zero when empty. The
prefix has total at most n, giving the binomial in (3).
Under the [prefix recurrence](rank-prefix-input.md#exact-evolution-on-a-strip)
the sole input \(u_c\) updates v by an isolated inverse sweep
followed by addition of \(u_c\) to its last entry.

Within a group compare two starts whose U words first disagree
at offset d. The two prefixes v coincide at d because they have
received the same inputs so far. In each of the two adjacent
pairs \(s,s+1\), one charge is known zero at d in both copies.
If \(x_s>0\), site s cannot be born on this transition.
If \(x_s=0\), site \(s+1\) cannot receive a positive amount.

Color the seven vertices according to whether the charge changes
between the copies at d. Keep the available edges between unlike
colors. **All these readings branch at d**, by injectivity in
the changed input. At least two vertices are unchanged.

* If just one vertex changes, the retained graph is a star,
  possibly missing the changed vertex's partner in an adjacent
  pair. It contains c and at least one whole adjacent pair.
* If two or more change, the graph is connected. Each vertex
  misses at most one edge to the opposite class. The smaller
  class has size at least two and its vertices share neighbors
  pairwise since the larger class has size at least four.
  Every vertex of the larger class has a neighbor.

In either case take a tree spanning the component of c.
For fixed initial v, the tree readings of length \(d+1\)
determine all its charge words. Indeed on **each** transition,
the current v identifies a zero charge in the intact pair.
Recover the other vertices successively along the tree.
In particular \(u_c\) is now known, giving the next v.

If one vertex s was missed, it lies strictly before c. The
replayed prefix supplies its incoming fluxes \(F_s\) through
the entire word. Give the final remaining count \(y_s\) in
at most \(n+1\) ways. Recover its charges backwards. A positive
flux h means a birth, giving \(u_s=y_s'-h,\ y_s=0\).
Otherwise \(u_s=0,\ y_s=y_s'-F_s\). This handles the last
episode even if its collisions occur beyond the observation.

## Counting the branches

Within each group of starts take the tree of prefixes of U.
For every child of a branching node at depth d choose one
witnessing start and a sibling's start. The preceding argument
associates to them a tree of at most six comparison edges.
Each chosen comparison's length-\((d+1)\) word extends a
d-word with at least two possible next letters in the full
cyclic comparison word. There are at most \(36H^2\) such
extensions per edge by the
[branch bound](rank-block-breaks.md#how-many-words-can-branch-at-a-given-length).

The tree has constantly many choices. Its edge words and at
most one final count specify the U child, so the number of
children of branching nodes is \(O((n+1)H^{12})\) per depth
in this group. Starting with one empty word, sum the increases
in factor count through depth k. Then sum over the initial
groups and divide by k. This proves (3). Grouping before
branching is essential for the common zero argument.

## Averaging the comparisons

Fix any target pile h. Use two strips indexed by \(q=0,3\) and
independent uniform shifts \(0\le z_q<m\). Their boundaries are
\[
 \begin{split}
 l_q&=\begin{cases}
       h-(q+1)m+z_q & h\ge4m+7,\\
       0 & \text{otherwise},
      \end{cases}\\
 r_q&=\begin{cases}
       h+1+qm+z_q & h+4m<n,\\
       n & \text{otherwise}.
      \end{cases}
 \end{split}
\]
They contain h and have width at most \(8m+7\). For each take
the list of seven charges ending at its left boundary and the
single charge at the right boundary, omitting exterior inputs.
The [strip calculation](rank-charge-bands.md#a-strip-costs-eight-charge-words)
gives at most
\[
                  C=(n+1)^{14}\binom{n+8m+8}{8m+8}
\]
possible output k-words per fixed input k-word for either list.
By the [two alternative lists lemma](rank-charge-pairs.md#two-alternative-lists)
\[
 \log E(x_h)\le \log C+O\left(1+
     \sum_{i\text{ in first},\ j\text{ in second}}\log E(u_i,u_j)\right).
                                                               \tag{4}
\]

For each cross pair of list positions the sites i,j are
independently uniform in intervals of length m. They are at
least m apart. On the same side of h the separation before
shifts is at least \(3m-6\), and on opposite sides at least
\(4m+1\).

After choosing i,j draw \(a,b,c\) independently from
\[
               [1,6m],\qquad [8m+1,14m],\qquad [16m+1,22m]
\]
respectively, dropping choices that would put any of the five
head sites within distance strictly less than m of i or j.
At most \(2m\) choices per prescribed site are lost in each
interval, leaving at least \(2m\) choices each. The two
adjacent pairs and c are also at distance at least m from
one another.

Thus each of the nineteen unordered edges used in (3) takes
any prescribed pair with probability \(O(1/m^2)\). For two
head groups condition on both i,j. For one head group and
one target use the target's marginal probability \(1/m\)
and then the conditional probability of the head site.
Consequently \(\mathbb E\log H=O(L_m/m^2)\) by bounding
the maximum by the sum of nonnegative logarithms.

Use (3) with \(c\le22m\) and take expectations in (4).
All initial data cost \(O(m\log(2n/m))\) bits, proving (2).
Under (1) we have \(L_m=o(n^3)\). Set
\(m=\lfloor\delta n\rfloor\) for any fixed \(0<\delta<1/32\).
The upper limit of \(\log D/n\) is at most
\(O(\delta\log(2/\delta))\). Sending \(\delta\) to zero proves
the claim by the [site counter](local-history.md).

## Checks

The [finite checks](test_rank_charge_sums.py) enumerate all 71
nonempty change sets consistent with an unchanged site in each
head pair. For each set they recover \(2n\) transitions at a
cyclic start on each of widths 16, 21 and 22. Each edge has
independently permuted alphabets at both ends before modular
addition. The checks include backward recovery for a missed
site and verify the separation and sampling bounds at two
scales.
