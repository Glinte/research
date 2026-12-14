# A fixed suffix or independent periodic strips on the same lap

In the [common period test](rank-spread-period.md) two
different branches can omit completely different suffixes,
even after aligning their clocks. There are two ways the
exponential growth obstruction could survive. One has **the
same suffix across all branches**. The other requires a
positive density of bounded strips with **every binary
combination of two fixed motions**, realized on the same
packed lap. Each choice still leaves many levels of branching.

Use the collision pair or the three support bits and the
earliest-occurrence count C of the [tree test](rank-spread-tree.md#a-test-with-one-size-parameter).
Times are ordinary output indices, common to every observation.
A periodic trajectory on an interval longer than its period
will be described by its row at **absolute time zero** in its
periodic extension. The extension need only agree with the
packed trajectory on the stated interval.

## Statement

Suppose the factor ratio B of the test exceeds \(2^{\epsilon n}\)
along a subsequence for some fixed positive \(\epsilon\).
Pass to a further infinite subsequence. There are integers
\(m\to\infty\), \(m\le (\log_2 n)/4\), and one common
period \(Q=2^{o(m)}\) with the following conclusions.

There are \(2^{\Omega(n)}\) disjoint trees of m consecutive
levels from the same larger tree. The top of each serves as
its enclosing interval. Use \(d=O(m)\). Each exclusive part
of every node has \(2^{\Omega(n)}k\) fresh k-words. The
ranges, rounded lengths and rounded counts agree by level
across the whole forest, with distinct projected rows as in
the tree test. At corresponding nodes of different trees,
specified by binary address, the omitted suffixes relative
to the respective tops agree in absolute time, including on
the two exclusive parts taken separately. All corresponding
start, split and end ticks agree modulo Q.

One of these two additional properties holds throughout
the forest. All selections can be made the same by address
in every tree.

1. **One suffix.** There is a binary subtree of
   \(\Omega(m)\) synchronized levels. Take the entire suffix
   of ranks omitted between its top and a last-level
   exclusive part with smallest right rank. One Q-periodic
   motion of this suffix works everywhere. More precisely,
   at each node and each exclusive part, restrict this
   motion to the ranks omitted there relative to the
   subtree top. Those positions agree with the actual
   packed motion throughout that interval. This includes
   comparing *different* binary addresses. Even a subtree
   with no rank losses would qualify.
2. **Independent strips.** Fix a positive width s and mass w
   and two different periodic trajectories on s sites with
   w particles, independent of n. There are \(\Omega(m)\)
   disjoint s-site strips among the sites lost by the
   midpoint level. Each strip is exactly the site difference
   between two consecutive levels and loses w ranks there.
   On each strip choose either of the two trajectories,
   translating sites but keeping the absolute clock.
   Every assignment occurs at some midpoint node. It holds
   for that node's **entire interval**, with each chosen
   motion already valid from the child interval at which
   its strip was omitted. Every such assignment admits a
   binary subtree of \(\Omega(m)\) synchronized levels
   below its midpoint node. On every node and exclusive
   part of that subtree the entire suffix omitted relative
   to the original m-level top has period Q.

In the second case the two motions on a strip are different
at **every** aligned tick. On the interval of any one such
midpoint node, substitute the chosen strips in any combination
while leaving all other sites untouched. The result is a
legal finite Catalan trajectory, since the first site of each
strip and its right exterior stay empty. In particular the
gate reaching the next strip never changes the empty separator.
The mass and starting rank of each strip are fixed, so the
prefix inequalities come from the corresponding actual rows.
The substitutions themselves need not be packed phases.
The independent choices *on* the packed lap can have different
surroundings.

In fact one can observe the independent choices with **one
support bit per strip**, at the same relative site in every
strip. Take one residue class modulo a fixed positive integer
q independent of n. Every assignment of the bits holds on
every output in this residue throughout some midpoint node.

To see this take q a common period of the two fixed strip
motions. They cannot have equal support at all q phases.
Otherwise follow an occupancy difference in inverse time as
in the [support characteristic](support-history.md#1-differences-move-along-nonmerging-characteristics).
The right exterior stays empty, so the final site has at most
one particle and cannot differ. A difference at an earlier
site i stays if its right neighbor is occupied and moves one
step right otherwise. In the first case the total mass M
through i within the strip increases by one. In the second
case the mass through the new site equals the old M. Thus
\(i+M\) would grow by one each step forever, although it is
bounded by \(s+w\). This argument allows the leading empty
separator in each strip. A site and phase distinguishing the
motions now give the required common bit.

The [nested-gap example](rank-gap-branch.md) allows a similar
choice of phases by varying the initial row. Here the choices
must coexist in every tree on one packed lap with exponentially
long intervals. Neither possibility has been ruled out. Ruling
out both would give subexponential counting by the tree bound.

## Recovering bounded strips from a sequence of trees

Use the synchronized tree of height \(H=\Omega(n)\) from the
[local assertion](rank-spread-tree.md#a-test-with-one-size-parameter).
Its exclusive parts have count \(2^{\Omega(n)}k\). Take
only the last half of its levels. For successive levels let
z be the sum of the four decreases in right site, right rank,
rounded log length and rounded log count of the nodes. These
are common across each level and have bounded average D, as
in the [block argument](rank-spread-period.md#choosing-a-block-of-levels).
We may take \(D\ge1\).

We need the costs to have **uniformly small tails** in a
selected block, even at some fixed cutoff. Here is why
passing to a subsequence suffices. For each positive integer
v take the fraction of transitions with cost v. Pass to a
diagonal subsequence on which each fraction converges to
\(p_v\). Then \(\sum v p_v\le D\) by finite truncation.
Choose increasing finite cutoffs \(B_j\) with
\[
                  \sum_{v>B_j}v p_v < 2^{-3j}.
\]
At stage r take \(m=2^r\) consecutive levels, taking n
sufficiently large on the subsequence, with
\(m\le(\log_2 n)/4\). For a uniformly random such block
the mean internal cost per level has expectation at most 2D.
For each \(1\le j\le r\), the mean contribution just from
\(B_j<z\le 16Dm\) has expectation at most \(3\cdot 2^{-3j}\)
by finite convergence and the same end correction. There
exists a block whose total cost is at most \(16Dm\) and
whose mean contribution in each such band is at most
\(8\cdot 2^{-j}\). Indeed the sum of the Markov failure
bounds is at most
\(1/8+(3/8)\sum_{j\ge1}2^{-2j}<1\).
The total bound makes the upper cutoff automatic. Thus on
these selected blocks
\[
        \sum z_i=O(m),\qquad
        \lim_{b\to\infty}\limsup
           m^{-1}\sum_{z_i>b} z_i=0.                         \tag{1}
\]
In particular the sum at **any** diverging cutoff is
\(o(m)\). The original tree has bounded losses from a node
to either of its exclusive parts, so a sufficiently large
constant times m works for d, including rounding errors.
The top count and length requirements hold by exponential
freshness. There are exponentially many roots at the first
selected level since it lies in the second half.

## A common clock and a cut halfway down

For a node X and its child Y read the s sites lost on the
right, including the first empty separator. They contain
the w omitted ranks. Both s and w are at most the cost of
the transition. Throughout Y they evolve autonomously with
empty right exterior. They have a periodic extension of
period at most \(4^{z_i}\) by the [strip bound](rank-spread-pairs.md#the-local-test).
Indeed the interval is exponentially long in n, and all
possible strip states number at most
\(\binom{w+s}{s}\le 4^{z_i}\). The sweep on fixed mass is
a permutation. The empty strip has period one. The argument
also applies from a node to its exclusive parts with bounded
cost. All these intervals contain every phase of their
extensions.

For each m-level tree store these absolute-time-zero rows
for every transition and every exclusive part by binary
address. This takes \(O(2^m m)=o(n)\) bits. Keep a largest
class of trees. Omissions accumulated down a path are disjoint
strips, with every earlier motion still valid on every later
interval. Thus corresponding addresses in this class have
identical suffix motions in absolute time.

Put \(K=\lfloor(\log_2 m)/4\rfloor\). In one tree take
paths to the last level and freeze the rows above on the
transitions with \(z_i>K\) by a largest-class selection.
This costs \(2\sum_{z_i>K} z_i=o(m)\) bits by (1). Keep
the same paths in every tree. Use
\[
                     Q=(4^K)! \prod_{z_i>K} P_i ,
\]
where \(P_i\) is the period of the fixed strip. Since
\(\log_2 Q\le 2K4^K+2\sum_{z_i>K}z_i=o(m)\), this is a
common short period on every retained path, including any
exclusive part of a node on it. By a further coloring with
\(O(2^m\log_2(2Q))=o(n)\) bits keep the indicated agreement
of endpoint and split residues by address across the forest.

There remain \(2^{m-1-o(m)}\) terminal paths in each tree.
Number levels from 1. At level \(h=m/2\) there are
\(2^{h-o(m)}\) nodes each with \(2^{m-h-o(m)}\) retained
terminals below. Indeed discard nodes having less than half
the average over all \(2^{h-1}\) nodes. The rest contain
at least half the terminals and none contains more than
\(2^{m-h}\).

We use the [profile count](rank-spread-period.md#retaining-many-binary-splits)
twice. Any \(2^{\Omega(m)}\) marked leaves in a tree of
at most m levels give a synchronized binary subtree of
\(\Omega(m)\) levels ending at marked leaves. Indeed the
number of attainable level sequences equals the number
of marked leaves, while the number using at most
\(\delta m\) levels is at most
\(2^{O(\delta m\log(1/\delta))}\) for small positive
\(\delta\). In particular every retained midpoint node
just described admits the required later subtree.

## Comparing the midpoint suffixes

Take the vectors of absolute-time-zero strip rows on the
paths to these midpoint nodes. If fewer than \(2^{m/6}\)
different vectors occur then some one vector occurs at
\(2^{\Omega(m)}\) such nodes. Apply the profile count to
these nodes and remove the last level of the resulting
subtree. Each remaining exclusive part then contains a
chosen midpoint descendant. All ranks omitted on it are
among that descendant's omissions. Their motion has period
Q on the exclusive part and agrees with the common vector's
motion throughout the descendant, hence everywhere on the
part. This works also for the node itself. Deleting any
ranks already omitted at the new top proves the first case.

Otherwise fix a constant b with
\(\sum_{z_i>b} z_i < m/48\) eventually by (1). Freeze
those coordinates too, losing at most \(m/24\) bits. We
still have at least \(2^{m/8}\) distinct vectors. Group the
remaining coordinates by their pair \((s,w)\) of sizes, with
at most \((b+1)^2\) groups. Their numbers of distinct
projections multiply to at least the number of vectors.
One group therefore has \(2^{\Omega(m)}\) projections,
on a fixed finite alphabet of possible strip rows.

For clarity, over an alphabet of size a, a family on L
coordinates with no d+1 coordinates admitting two letters
each in every binary combination has size at most
\[
                \sum_{i=0}^d \binom Li \left(\binom a2\right)^i .
\]
Project off the last coordinate. Count each prefix once,
then bound its extra copies by the number of unordered
pairs of last letters extending it. The prefixes having
both extensions for one fixed pair cannot realize d such
coordinates. Summing and inducting gives the formula.
Since \(L\le m\), exponential size forces
\(d=\Omega(m)\). A single pair of letters occurs on
\(\Omega(m)\) of those coordinates. Their isolated
trajectories cannot coincide at any aligned tick by
invertibility. Pass to a final subsequence fixing the case,
sizes and pair if necessary. This proves the alternative.

## Two independently chosen phases at width 35

The [checker](rank-spread-tail.py) gives a small realization
of the strip choices, including the nesting of the covers.
Use the collision pair at site 19 and k equal to 32. Number
ordinary outputs from 1 through 201661 and sites from zero.
On an s-site prefix take the inclusive intervals below.
Split each just after the middle tick in the table, with no
overlap. The first interval has two children and each of
those has two children, one per side.

| s | First | Split | Last | Ranks in prefix | Left fresh | Right fresh |
|---:|---:|---:|---:|---:|---:|---:|
| 35 | 1 | 100000 | 201661 | 35 | ≥3428 | ≥1381 |
| 32 | 26591 | 37400 | 37633 | 33 | ≥3342 | ≥86 |
| 32 | 164030 | 164270 | 175072 | 33 | ≥76 | ≥1305 |
| 29 | 26620 | 34189 | 37350 | 31 | 1675 | 1667 |
| 29 | 37473 | 37536 | 37622 | 31 | 23 | 32 |
| 29 | 164043 | 164143 | 164192 | 31 | 31 | 18 |
| 29 | 164315 | 168805 | 175045 | 31 | 655 | 650 |

Each side visits every site of the indicated prefix while
the next site stays empty. At each level all rows projected
onto the indicated ranks are different throughout, including
between different intervals. The fresh counts only use words
wholly in last-level intervals and test against all earlier
occurrences across all sites.

On sites 29–31 and 32–34 take the two motions alternating
011 and 020. Label a motion zero if its row at even times is
011, one if it is 020. In chronological order the last four
intervals carry the pairs **01, 11, 00, 10**. Each pair lasts
at least 150 outputs. The supports at sites 31 and 34 give
the complemented bits on every even output in that interval.
The checker verifies the replacements
by all four phase choices on each interval using the full
ordinary sweep. This example has unequal rounded lengths
and counts in the last level. It demonstrates independent
phases in one packed lap, leaving the stronger synchronized
tree requirements open.

This particular pair is impossible on even packed laps. In
the [alternating sectors](support-alphabet.md#two-ticks-at-even-width)
a positive even pile must be a right member. The parity of
the middle site and the time therefore fix which phase can
contain 020. Indeed any two alternatives at even width must
use at least four sites per strip. The empty initial separator
leaves at most two sites in a three-site strip. Its mass is
even since its zero boundaries cannot split a positive odd
pair. If it is nonempty, its last pile is at most one on the
cycle. Positive mass at least four would force the middle pile
always at least three, increasing the last pile by one on
every ordinary sweep. At mass two only 011 and 020 remain.

    python3 rank-spread-tail.py
