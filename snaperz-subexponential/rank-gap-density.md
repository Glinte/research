# Independent local choices at first coverage

Here is a spatial test for the size M of the
[productive prefix graph](rank-gap-root.md). It works directly for
the [merge count](rank-merge.md) J as well. If M is exponential,
**linearly many disjoint blocks of a fixed size must simultaneously
exhibit the same two local histories up to translation, in all
binary combinations**. The first and last ranks in each block
agree throughout the two histories. Even allowing the samples to
be taken at different times for different ranks, the interiors
must stay distinguishable.

The sample within each witness can be selected adversarially.
The choices must occur on a single packed lap. This gives a
necessary pattern for exponential M independently of the
[long repeated intervals](rank-gap-products.md) forced when M is
small and the period is large. The growth of M and J is open.

## Sampling one phase per endpoint

Use one of these families of size N.

* For \(N=M\), take one occurrence of each productive vertex
  \((a,y)\). Use its witness from just after the preceding
  contact at a through the event tick. Any subset works too,
  for instance just the full-width vertices.
* For \(N=J\), take one occurrence of each distinct normalized
  endpoint, one witness and one internal cut first contacted on
  the final output of the witness. Again arbitrary subsets work.

Write the particle range as \(l+1,\ldots,l+w\), with \(l=0\)
for M. Use relative cut a, so the designated contact is at
\(l+a\). Select **any one output s in each witness**, separately
for every member. Read the actual packed history starting at s
for \(h+1\) frames, continuing cyclically even outside the witness.

For each fixed \(l,w,a\) the sample rows at s are all different,
even after subtracting their first site. Indeed run the sampled
range in isolation to the first a-contact at or after s. This
recovers the designated endpoint since both exterior cuts are
free through the end of the witness. No duration or offset is
needed. This is the only use of first coverage. In particular
one can also apply the result to \(N=p\) by using all ordinary
outputs as samples of the entire row, without a designated cut.

## What must occur

A block consists of b consecutive ranks. Its history gives the
positions in the original coordinates at times \(s,\ldots,s+h\).
A [staggered section](rank-gap-peaks.md#undoing-a-staggered-section)
of such a history takes rank j at offset \(t_j\) with
\[
          0\le t_j\le h,\qquad t_j-t_{j+1}\in\{0,1\}.
\]
It is nondecreasing by the rank sweep. For a section
\(x_1,\ldots,x_b\) use the clipped gap word
\[
        \big(\min(K,x_{j+1}-x_j)\big)_{j=1}^{b-1}.
\]

**Theorem.** Fix \(\epsilon>0\). There exist positive constants
\(c,\delta,\eta\) and integers \(K,B\) depending only on
\(\epsilon\). Whenever \(N\ge 2^{\epsilon n}\) at sufficiently
large n, for **every** integer \(B\le b\le c n\) set
\(h=\lfloor\eta b\rfloor\). One can select

* a common range and designated cut,
* at least \(c n/b\) disjoint b-rank blocks of that range, all
  avoiding the designated cut internally,
* two histories per selected block, each history of \(h+1\)
  frames, agreeing exactly on the first and last h ranks of
  that block at every frame.

Every binary combination of the selected histories is realized
by at least \(2^{\epsilon n/4}\) different members of the family.
The two histories at each block have the following separation.
Take **any** staggered section in each of the two, allowing
different offsets in the two sections. Their clipped gap words
differ in at least \(\delta b\) places. This includes every
pair of horizontal frames, even at different times.

All blocks can be chosen from one partition into b-rank blocks
starting at the first particle of the range. One may discard its
last complete block as well. The samples may depend on b, and
any additional label with \(2^{o(n)}\) values can be held fixed
across the entire selection. For example one can match the dyadic
scale of the witness length and the phase of the sampled output
modulo a polynomial in n.

For fixed \(b\ge B\), one can further require the **same pair**
on every block after translating by the common first position of
that block on frame zero. This reduces \(c n/b\) to \(c_b n\)
for some \(c_b>0\). It follows that \(N=2^{o(n)}\) is equivalent
to absence of a positive density of independent copies of any
such fixed pair. More precisely, for each fixed b, positive h,
K and pair with agreeing first and last h ranks and disjoint
sets of clipped section words, ask that the maximum number of
disjoint blocks realizing all combinations be \(o(n)\).
For this test one realization per combination suffices. Necessity
follows since d blocks already require \(2^d\) members. For
sufficiency apply the theorem at fixed b on any exponential
subsequence, then pass to a common translated pair.

A different sufficient test is to rule out even a fixed number
of independent blocks with the stated separation and common
boundaries at all sufficiently small **linear** block sizes.
Indeed \(b=\lfloor\lambda n\rfloor\) gives at least
\(c/\lambda\) choices for any sufficiently small fixed
\(\lambda>0\).

## Two consequences for local tests

One can test just **one binary comparison** at each rank on
the sampled row. For any fixed integer \(k\ge1\) write
\[
               [P_{i+1}(s)-P_i(s)\ge k].
\]
If N is exponential along a subsequence, for some fixed k and
some fixed b there are linearly many cuts of a single residue
modulo b on which these bits realize all binary patterns.
Indeed take the repeated translated pair at fixed b. Its two
frame-zero clipped gap words differ, so use one differing index
and one separating threshold \(k\le K\) throughout. The choices
of index and k can be held fixed on a subsequence. Thus
sublinear shattering size for each separate comparison also
characterizes subexponential N. The stronger theorem requires
the variations to persist in time and agree near every boundary.

For an explicit estimate let \(d_k\) be the maximum shattering
size for comparison k, separately within a single \(l,w,a\).
For any \(1\le T\le n\),
\[
 N\le n^3\binom{n+\lfloor n/T\rfloor}{\lfloor n/T\rfloor}
                  \prod_{k=1}^T\sum_{j=0}^{d_k}\binom nj .
\]
Indeed each comparison contributes its binary shattering bound.
This follows from the induction below using the single edge on
two letters, so the edge count factor is one. The T comparison
words give all gaps clipped at T. At most \(\lfloor n/T\rfloor\)
can saturate since their sum is at most n. Supply their excesses
by the binomial coefficient, recovering the normalized sample.
For example \(d_k=O(n^\alpha k^\beta)\) uniformly, with
\(0\le\alpha<1\) and \(\beta\ge0\), gives
\[
      \log N=O\left(n^{1-(1-\alpha)/(\beta+2)}\log n\right)
\]
by taking T of order \(n^{(1-\alpha)/(\beta+2)}\).

The fixed borders also allow a local replacement operation.
Take \(h\ge2\) by increasing B. Retain the **entire** packed
history over the \(h+1\) frames of one realization and replace
the chosen blocks by any combination of the two histories.
This gives a valid finite trajectory of Catalan rows. Rank i
still has position at most \(i-1\), and order across a join
is unchanged. Each particle update uses only that particle
and its two neighbors, with the left neighbor already updated.
For an interior particle the triple comes from its own block.
For an end particle the triple agrees with the original triple
since the first two and last two ranks of the block are fixed.
The same holds just outside. The substituted trajectory need
not occur on the packed lap. What occurs there for every choice
is the projection onto the selected blocks, with other ranks
allowed to change.

## Holding the boundaries fixed

All logarithms are binary. Fix \(l,w,a\) and any extra label
by taking a largest class. This costs
\(o(n)\) bits. Partition into full b-rank blocks and a remainder.
Discard the remainder, the last full block, any block crossing
the designated cut, and all blocks whose first-to-last span
at the sampled output exceeds \(A b\). Here A is a large fixed
integer. The disjoint spans sum to at most n, so the total
number of discarded ranks is at most \(3b+n/A\).

Record the discarded blocks in a mask of length at most \(n/b\).
Freeze the positions at s of every discarded rank and also the
first and last h ranks of each surviving block. This prescribes
at most
\[
             k=3b+n/A+2\eta n
\]
positions of one ordered row on n sites. There are at most
\(\binom{n+\lceil k\rceil}{\lceil k\rceil}\) possible lists,
since their rank indices are already fixed. Finally freeze the
trajectories of both end ranks of each of the two h-rank borders
of each block. This costs at most \(4h(n/b)\log 3\) bits by
unit speed. The whole borders now agree at every frame. Indeed
the interior ranks of a border evolve deterministically between
the given end trajectories by sweeping from left to right.

Choose A large, then \(\eta,c\) small and B large. Since
\(\log\binom{n+u}{u}\le u\log(e(1+n/u))\), the total cost
including the initial labels can be made at most
\(\epsilon n/4\). Later decreases in \(\eta,c\) and increases
in B are allowed, keeping \(1\le h<b/2\). Thus there is a class
of size at least \(2^{3\epsilon n/4}\) with all these data fixed.

Let m be the number of surviving blocks. The members of the
class give **different words of length m** over local history
alphabets since the discarded positions are fixed and different
sample rows were taken. Each alphabet has size at most
\[
                    \binom{(A+1)b}{b}\le 2^{Cb},
                    \qquad C=A+1 .
\]
In fact the first position is fixed, the initial span is at most
\(A b\), and the rest of the history follows from this initial
row and the fixed boundary trajectories. This argument also
explains the fixed-b refinement. After translating, there are
only finitely many possible initial rows and end trajectories,
so one pair occurs on a positive fraction of the chosen blocks.
Restrict to those blocks and let the other choices be arbitrary.

## Few histories admit a close section

Join two letters at a block by an edge if **all** pairs of their
sections have clipped distance at least \(\delta b\).
For any \(\gamma>0\), by choosing \(\eta,\delta\) sufficiently
small and \(K,B\) sufficiently large, every nonempty independent
set in this graph has size at most
\[
                              D=2^{\gamma b}.
\]
Here A has been fixed first.

To prove this fix one history in the independent set. Every other
history admits a section close to some section of the fixed one.
There are at most
\[
               (h+1)\sum_{j=0}^h \binom{b-1}{j}
\]
schedules for each, by giving the first offset and the drops.
Every section has span at most \((A+2)b\) by unit speed.
Consequently two close sections have **unclipped** gap words
differing in at most \(\rho b\) places, with
\(\rho=\delta+2(A+2)/K\). Indeed there are at most
\((A+2)b/K\) saturated gaps in each. For the two given schedules,
the number of possible new gap words is at most
\[
          \sum_{j\le \rho b}\binom b j
                    \binom{(A+2)b+j}{j}.
\]
Give the changed positions and their nonnegative values with
the indicated bound on the sum.

The first rank of the new section is supplied by its boundary
trajectory. Its gap word now gives the entire section, which
recovers the history. To see the latter, restore both border
endpoints from their known trajectories whenever needed. Undo
all interior gates in decreasing order of time and within a
time in decreasing rank. For a gate at time t the left neighbor
is needed at t and the right at \(t-1\). They are available
by the section inequalities and this order. The gate is an
involution with these neighbors fixed, as it exchanges the two
sites just at and one past the left neighbor if the latter
site is allowed by the right neighbor. This yields the original
frame and the fixed borders give the subsequent ones.

The logarithm of the two schedule counts and the gap word bound
together, divided by b, is at most
\[
  O\big(\eta\log(2/\eta)+\rho\log((A+3)/\rho)
                    +\log(b+1)/b\big).
\]
This proves the independent set bound. The small slope budget
in the schedules allows the sections to be chosen separately
for the two histories.

## Extracting independent choices

Here is the elementary form of the shattering argument needed
for these graphs. For a family F of words on m coordinates,
call a set of coordinates shattered if an edge can be given at
each of them such that the projection of F contains every
combination of the two endpoints. If the largest such size is d,
the alphabets have size at most L and the graph independence
numbers are at most D, then
\[
             |F|\le\sum_{j=0}^d \binom mj D^{m-j}L^{2j}.
\]
For each prefix of length \(m-1\), the number of possible last
letters is at most D plus the number of edges among those letters.
Indeed removing one endpoint per edge leaves an independent
set. The family of prefixes has shattering size at most d.
For each fixed edge the family of prefixes admitting both last
letters has size parameter at most \(d-1\), since that edge
can be appended. Summing and inducting on m gives the formula,
including the case \(d=0\) when the edge families are empty.

Take \(\gamma=\epsilon/16\) and \(1/B\le\epsilon/16\).
Before applying the formula, discard each member whose projection
onto **some** set of at most \(r=\lceil c n/b\rceil\) surviving
blocks occurs fewer than \(2^{\epsilon n/4}\) times in the class.
The number discarded is at most
\[
             2^{m+Cbr+\epsilon n/4}.
\]
As \(b\le cn\), decreasing c so that \(2Cc\le\epsilon/16\)
leaves at least \(2^{\epsilon n/2}\) words for large n.
The formula with \(L=2^{Cb}\) gives
\[
            \epsilon n/2\le m+\gamma b m+2Cb d.
\]
Thus \(d\ge c n/b\), decreasing c if needed. Retain r of these
coordinates. Every combination there has a surviving representative
and hence the required multiplicity in the original class.
This proves the theorem.

## A square at packed width 69

The [scanner](rank_gap_density.py) uses the productive vertices
directly. It tests arbitrary disjoint blocks, with an independent
choice of the pair at each block. It can start at the beginning,
middle or end of the designated witness. From a vertex it reads
earlier frames by isolated reversal. For the h subsequent steps
it omits the last h ranks of the vertex, because dependencies
from the right travel left by at most one rank per sweep.
Thus the observations used are exact even if the witness ends
immediately. A dynamic program minimizes clipped distance over
all pairs of staggered sections in \(O(b(h+1)^2)\) operations,
keeping the two current offsets. The search for a maximum product
is exhaustive. This is a finite check on a supplied graph or a
literal lap.

    python3 rank_gap_density.py 69 6 2 --staggered
    python3 -m unittest rank_gap_density_tests

Among 8821 vertices there are four at cut 16 and width 42
giving every combination on ranks 17–22 and 24–29. On the first
block the two histories at offsets \(t=0,1,2\) are
\[
        (15-t)^4\,17^2,\qquad (15-t)^2\,17^4 ,
\]
where exponents are repetition counts. On the second they are

| t | First choice | Second choice |
|---:|:---|:---|
| 0 | 17 17 17 19 19 19 | 17 17 17 17 17 19 |
| 1 | 17 17 18 18 18 18 | 17 17 17 17 18 18 |
| 2 | 17 18 18 18 18 18 | 17 17 17 18 18 18 |

With \(K=2\), the minimum section distances are respectively
two and one. The example uses one fixed rank at each end and
two steps forward. The tests compare the sampled histories with
direct packed sweeps and the minimum distances with enumeration.
This square alone gives no asymptotic estimate.
