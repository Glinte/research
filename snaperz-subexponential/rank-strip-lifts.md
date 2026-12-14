# Propagating productive prefixes to shorter packed laps

Let M count [productive types](rank-gap-root.md). Here is a
growth test for M that compares **different packed widths**.
It also gives a tree of choices in the direction of *increasing*
width. The [first occurrence forest](rank-gap-forest.md) branches
in the other direction, toward smaller widths and disjoint
intervals. Here all the paths share one long lower history and
branch in the particles on its right.

Pool the productive types on packed laps of widths 2 through N.
Keep each type \(v=(c,y)\) just once. Let \(w(v)=|y|\) and
let \(m(v)\) be the **first packed width** where it occurs.
Write V for the size of the union. Then
\[
           \max_{n\le N} M(n)\le V\le N\max_{n\le N} M(n).
\]
Thus subexponential growth of V and M are equivalent.

Consider two counts, each taken at least one.

* L counts distinct cut-one types. These are the instantaneous
  first components, whose successive gaps are zero or one.
* At a cut a, take a **fixed complete free excursion** of the
  first a particles with a fixed stationary site q of particle
  \(a+1\). Count the different productive parent types at the
  closing tick, using a itself as the supplying cut. Take A as the
  maximum over individual excursions, pooling the packed laps.
  In particular one fixes the whole left history and duration.
  One may take this maximum within a single lap first, at a
  loss of at most a factor N.

**Theorem.** Suppose \(\log L+\log A=o(N)\) and on a subsequence
\(V\ge2^{\epsilon N}\) for a fixed positive \(\epsilon\). Use
any integer d with
\[
             \log N+\log A=o(d),\qquad d=o(N).
\]
At every sufficiently large N of this subsequence there is a
single packed lap of width \(m=\Theta(N)\) with the following
properties.

1. A fixed complete free excursion at a cut of rank
   \(\Omega(N)\) recurs on \(2^{\Omega(N)}\) disjoint intervals.
   The excursion has at least \(\Omega(N/d)\) outputs.
2. On the right there are \(\Omega(N/d)\) disjoint strips
   in increasing rank order, each using \(\Theta(d)\) ranks
   and \(O(d)\) sites. Their rank and site ranges are the same
   on every copy. Both exteriors of each strip stay free over
   each copy, treating an absent exterior as free.
3. Starting from the left, **each** selected strip offers
   \(2^{\Omega(d)}\) different histories after each choice
   already made. The options can depend on the earlier choices.
   All positions farther left agree for these options on the
   entire common excursion. The options within that strip differ
   at every aligned output. Every sequence of choices is realized.
4. Each choice takes the path to a particular productive type v
   of width the last rank of the strip. At each selected level
   \(m(v)\) is the same across the tree and these first widths
   are nondecreasing. All the intermediate choices are themselves
   realized in those smaller or equal packed widths. When
   \(m(v)>w(v)\), its projected row y **cannot even be a phase**
   on the packed orbit of width \(w(v)\).

Here and below logarithms are binary. At a selected level each
choice is visible already on the **whole free excursion at that
level's left cut**, including the part outside the common bottom
excursion. Those longer excursions are identical on the left
across the options at the given node. They grow by containment
up the path.

Thus bounding L and A and excluding this tree would give
subexponential M. Conversely the tree requires exponential M
somewhere by its distinct top types. Bounds on M would apply
for instance to the [clipped power reduction](rank-strip-queries.md).
The growth estimates in the hypotheses and the exclusion of
such trees on packed laps remain open.

## A projected phase and its first width

A productive type fixes its list of children, including after
pooling the graphs. The [inverse rule](rank-gap-root.md#all-incoming-edges-can-be-read-on-one-isolated-cycle)
only uses the isolated inverse on its own row, ending at the
previous contact at its marked cut. Every possible child has
smaller width. Hence productivity by descent to cut one is
also intrinsic. In particular a type occurring at its first
width contains a copy of **every** descendant there. This gives
\(m(x)\le m(v)\) on every child-to-parent edge \(x\to v\).

If y occurs on the packed orbit at width \(w(v)\), run the same
inverse rule from that phase. The preceding contact at c lies
at or after the packed seam at zero, including when y is itself
the packed return. All cuts below \(w(v)\) meet in the witness
by inverse recovery. Hence the event is a full-width sink with
the same productivity and \(m(v)=w(v)\). This proves the
proper-width assertion. For example, discovery of a new proper
prefix at width m necessarily uses a different isolated orbit
from the packed orbit of its own width, even if its parent is
a full-width sink at m.

## Lifting through an excursion

At each nonleaf choose one child deterministically by type,
say the lexicographically least. This fixes a chain from a
cut-one type to every type and gives the same initial path
whenever two chains pass through the same vertex. A copy of the
top type lifts the entire chain into its physical history.

Suppose x on a chain has width a and a later vertex v has
width b. Put \(k=b-a\). Write y for the immediate parent of x
on this chain. Its cut is a. On its preceding free gap, particle
\(a+1\) stays at \(q=y_{\rm row}[a+1]+1\) in one-based notation.
The x event is strictly inside the gap. Given x and q this
whole gap is fixed on the left. It is the maximal interval
containing x on the isolated orbit below last position \(q-1\).
See [autonomous excursions](rank-prefix-excursions.md#why-entire-lists-can-be-erased).
In particular its length and x's offset are determined.
The witness of v contains this gap and the closing output.
Cut b therefore stays free throughout if present.

**Uniqueness.** With x, q and b given, the positions of ranks
\(a+1,\ldots,b\) at any specified output of this gap determine v.
They combine with the known left prefix to give the b-particle
row. Advance or reverse to the event of x. From there the parent
occurs at the next contact across a. Its width up to b is the
first cut untouched since the preceding a-contact, or b when
all lower cuts meet. Both contacts and the intervening rows
are available on the isolated b-particle orbit. Inverse recovery
includes the input of the first free sweep. Repeat at the
resulting width until reaching b. Every interval used lies in
the witness of v, with at most its preceding input added.
Thus the procedure is valid on every offered realization and
must reach the same v.

The argument also works from the **row at the x event alone**
when q is omitted, since its next rank supplies q. It uses no
bound on the time needed to find contacts. In particular it
works when x is an instantaneous leaf.

Let \(\ell\) be one plus the largest position of rank b in the
gap minus q. This is the site length of the right strip.
On successive segments of one chain these site intervals are
ordered and disjoint. Indeed, the next segment begins at the
stationary site of rank \(b+1\) in a free gap containing the
entire earlier one. Rank b stays at least two sites below it.
Thus on any partition of a chain into segments,
\[
                          \sum k\le N,\qquad \sum\ell\le N.     \tag{1}
\]

## A finite bound and a tree with common branching levels

For a target v descend its canonical chain to the first vertex x
of width at most \(w(v)-d\). Keep it, repeat from x, and stop
when there is no such vertex. Read the kept sequence upwards,
including the target. For every step \(x\to v\) keep the data
\[
                        b,\quad m(v),\quad q,\quad \ell .
\]
Then \(k\ge d\) and the immediate parent y of x on this chain
has width **greater** than \(b-d\). Write F for the number of
possible next v for fixed x and these data, restricting to
exactly this sampling rule. Then
\[
        F\le \min\left(\binom{k+\ell-1}k,\
                        A\binom{d+\ell}d\right).               \tag{2}
\]
The first bound counts sorted lists at the x tick by uniqueness.
For the second, the immediate parent costs at most A. It determines
all positions through its own width at that tick, leaving fewer
than d positions to specify.

Let \(j\le N/d\) be the number of steps. Give the first kept type
by the initial leaf of its chain, its own width and the extra
positions at the leaf tick. There are fewer than d extra ranks.
The number of possible initial types is at most
\(N L\binom{N+d}d\) by uniqueness. Counting the data, including
j, gives the finite bound
\[
 \log V\le
 \log L+\log\binom{N+d}d+O((1+N/d)\log N)
       +\max_{\rm targets}\sum_{i=1}^{j}\log F_i .             \tag{3}
\]
F may be defined by grouping only the actual next types
in the pooled chains. The first-width labels can be omitted
if working within one lap.

Under the hypotheses, all the costs before the maximum are
\(o(N)\). Fix one initial type, j and the data for **every**
step such that at least \(2^{\epsilon N/2}\) different targets
remain. Their sequences of kept vertices form a rooted tree.
The parent in this tree is unique by the deterministic descent.
At step i let \(D_i\ge1\) be a common bound for the number of
children at a node, using (2). Both \(k_i\) and \(\ell_i\)
are fixed by the data.

For an integer \(B\ge2\) say that a set J of levels is admitted
if one can keep B children per node on each level in J and
one child per node at all other levels, through to the last
level. Then the number of targets in this tree is at most
\[
      \sum_{J\ {\rm admitted}} B^{j-|J|}
                         \prod_{i\in J} D_i.                  \tag{4}
\]
Indeed induct on the remaining levels. For each admitted pattern
on later levels, if fewer than B immediate children admit it,
charge the continuation terms to the pattern omitting the
current level. Otherwise it extends with the current level and
the number of copies costs at most its \(D_i\). The two kinds
of resulting patterns are disjoint.

Take \(B=\lfloor 2^{\epsilon d/16}\rfloor\). There are at most
\(2^j\) terms and \(j\log B\le\epsilon N/16\). Hence for some
admitted J
\[
                       \sum_{i\in J}\log D_i\ge\epsilon N/3 .
\]
Discard levels with \(k_i+\ell_i>C d\). By (1) at most
\(s\le2N/(Cd)\) such levels occur. For \(s>0\) their combined
cost by (2) is at most
\[
   s\log A + s d\log_2\big(e(1+N/(sd))\big)
           \le o(N)+O(N\log(C+1)/C).
\]
Here we used the elementary binomial bound followed by concavity
of the logarithm. Take C sufficiently large depending on
\(\epsilon\). On the remaining levels \(\log D_i\le Cd\)
by the first bound of (2). Thus \(\Omega(N/d)\) admitted levels
remain. Removing levels preserves admission. Keep just one
branch through the first half of those levels. The final tree
still has \(\Omega(N/d)\) branching levels, all on strips with
\(d\le k_i\le Cd\) and \(\ell_i\le Cd\).

## Realization on one packed lap

Every target first occurs at the same m by the final data.
Realize one occurrence of each there. At a branching step
the lower x and q are common at each node, so its options have
the same entire projected excursion. The different v have
different strip rows at **every** aligned tick by uniqueness.
All successive gaps on a path are nested, since each step
contains the preceding parent witness inside its own free
gap. The rank and site bounds in (1) apply simultaneously.
The free exteriors make each strip autonomous on its interval.

Take the gap at the first retained branching level as the common
bottom excursion. Its cut is at least d times the number of
discarded initial branching levels. Its length is at least that
number because event times strictly increase along the chain
and the bottom gap contains those earlier events. This proves
both lower bounds in the theorem and \(m=\Theta(N)\).
For two targets, their first different option gives different
positions at every aligned output of this bottom excursion.
So they use different maximal gaps of the same cut, which are
disjoint. The same inverse lifting realizes each earlier chain
through v on the packed lap at its first width \(m(v)\).
This proves all assertions. Taking just one packed lap throughout
also gives the tree there without the first-width requirement.

### Independent binary tests at one output

At **any one** common offset of the bottom excursion one can
prescribe arbitrary bits on \(\Omega(N)\) fixed ranks among the
selected strips, with every prescription realized on that same
packed lap. Each bit tests whether the preceding rank gap reaches
one fixed positive integer threshold bounded in terms of
\(\epsilon\) alone. The selected ranks and threshold can depend
on the offset.

Indeed use just the internal rank gaps of the selected strips.
Their full vectors identify the choices, since the first site q
of each strip is fixed. With one rank coordinate per gap, padded
by zeros to length N, these vectors have sum at most N by (1).
There are at least \(2^{\gamma N}\) of them for some fixed
\(\gamma>0\). Clip entries at a large fixed H. At most \(N/H\)
entries per clipped vector need extra values and the total extra
sum is at most N. Their cost is bounded by
\(\binom{N+\lfloor N/H\rfloor}{\lfloor N/H\rfloor}\),
at most \(2^{\gamma N/2}\) for H sufficiently large. The
clipped vector is determined by its H threshold vectors, so
one threshold alone has at least \(2^{\gamma N/(2H)}\)
different binary vectors. The Sauer–Shelah bound gives the
claimed linear set of shattered ranks.

This conclusion concerns a single offset. The options on
different strips in the tree are conditional on those farther
left. No fixed Cartesian product of complete strip histories
or lower bound for the period of a strip is asserted.

## Time thresholds and a large immediate extension

A threshold variant permits a stronger duration conclusion.
Take an integer \(T\ge1\) and count all types with witness duration
at most T, getting \(L_T\) in place of L. The duration is one
plus the length of the gap at the supplying cut, with zero free
outputs allowed, and is intrinsic to the type. The cut-one
types have duration one.

If \(\log L_T=o(N)\) and the other hypotheses hold, the common
bottom excursion in the theorem can also be required to have
**more than T** outputs. During the sampling descent stop as
soon as a kept type has duration at most T. This only changes
the initial type count, now bounded by
\(L_T+N L\binom{N+d}d\). Every step except possibly the first
has lower type of duration greater than T. Its witness is
contained in the free gap of the immediate parent. Discarding
the first half of the branching levels therefore gives the
claim. If \(T\ge2^{\gamma N}\) for some fixed positive
\(\gamma\), every selected strip runs for exponentially many
revolutions. Indeed split it at any cuts staying free over
the common interval. The resulting isolated pieces have a
joint period at most \(4^{k_i}\) by the
[strip estimate](rank-gap-products.md#copies-at-offsets).
This extra conclusion depends on the stronger short-duration
hypothesis.

The remaining alternative of exponential A has a simpler
description. It forces **one** lift with exponentially many
right histories on a single packed lap. In the definition of
A fix the upper width b and first packed width m, losing at
most \(N^2\) in multiplicity. The copies at m have the same
projected excursion, since the parent determines it by
inverse recovery. Different upper types give different right
rows at each aligned output by uniqueness. Both k and the site
span must then be linear in N by the sorted-list bound, after
also fixing the span. On the input of the close these right
rows are Catalan after translation. Particle \(a+1\) attains
its maximum there on the parent witness, so the
[maximum argument](mass-kernel-rank.md#two-simultaneous-maxima)
applies. This alternative needs no lower bound for the duration.

## Checks

The [audit](rank_strip_lifts.py) pools literal productive graphs,
retains the first width and a physical occurrence per type,
and reconstructs each sampled lift from the row at its lower
event. It checks (1), (2), agreement of entire projected gaps,
separation at every offset, and the exclusion of a packed phase
for a newly discovered proper prefix. The [tests](test_rank_strip_lifts.py)
also compare grouping by an actual excursion with grouping by
its least child and q.

| N | d | V | L | A | Largest F |
|---:|---:|---:|---:|---:|---:|
| 15 | 1 | 246 | 159 | 24 | 4 |
| 18 | 2 | 381 | 237 | 38 | 6 |
| 22 | 3 | 509 | 331 | 47 | 6 |
| 25 | 4 | 653 | 419 | 61 | 7 |
| 27 | 3 | 816 | 491 | 83 | 10 |
| 29 | 4 | 1131 | 624 | 122 | 10 |

    uv run --locked pytest -q test_rank_strip_lifts.py
    uv run --locked python rank_strip_lifts.py 29 4
