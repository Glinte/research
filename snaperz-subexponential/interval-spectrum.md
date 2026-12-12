# An interval pairing bound independent of the order of the states

The [interval proposal](interval-pairing-proposal.md) seeks short
descriptions of Snaperz orbits by translations and reflections
between integer intervals. Here is a restriction on such descriptions
that allows **every numbering**, extra vertices, overlapping intervals
and arbitrary changes to the edges within components.

**Theorem.** On a finite integer interval take k equal-length
pairings, each preserving or reversing order between its two
intervals. Form the undirected graph of all pairs. Give vertices
weights in any abelian group, constant on r consecutive intervals.
The number of distinct component sums is at most

    5 (4k + 2r).

In particular, use weight one for cardinalities. The model allows
an arbitrary common decoder of a component sum, provided the same
sum always decodes to the same answer.

* On the full Catalan domain, representing all primitive periods
  as component sums, or functions of them, requires exp(Omega(n))
  pairings and weight intervals in total. This holds even just
  for silent inputs with maximum occupancy six. It also holds if
  the two orbit-generating reversors themselves are piecewise
  interval isometries, with no piecewise test needed to decide
  whether a given component has one or two cycles.
* On erodible inputs, the same lower bound holds for simultaneous
  **sums of occupancies at individual sites over a cycle**, or
  for the analogous vector of empty-site counts. It holds in
  the alternating sectors for every sufficiently large even
  width. The witnesses have constant primitive period, even the
  same terminal and erasure-time histories at each fixed width.

The [width adjustment](scanner-width.md) makes the first bound
apply even in the stopped root basin, the closure of the packed
root under ordinary and stopped sweeps together.

The first lower bound concerns a collection of cycles that the
canonical orbit never enters. The second needs more output than
the period. Neither excludes a construction that only has to give
the component size and midpoint bit of the specified packed state.

## 1. Neighboring labels

Label every position by its connected component. Mark all endpoints
of both sides of each pairing and all endpoints of weight intervals.
There are at most s=4k+2r marked positions. Call a label exceptional
if a marked position carries it. In particular the first and last
positions are exceptional. Make a simple connected graph on labels
by joining different labels that occur consecutively somewhere in
the list.

At all occurrences of an ordinary label the unordered pair of
neighbor labels is identical, including multiplicity. Indeed cross
one pairing at a time between these occurrences. At an unmarked
position the two neighbors go across that pairing too, possibly
in the opposite order. The same proof, stopping at the first
marked position reached, shows that every neighbor of an exceptional
label occurs next to a marked occurrence of that label. Therefore
the sum of the exceptional degrees is at most 2s and every ordinary
degree is at most two.

Delete the exceptional vertices of the simple graph. At most 2s
connected pieces remain since each has an edge to an exceptional
vertex. Each piece is a path, possibly a point. A cycle could have
no edge out. At least one end is attached to an exceptional vertex,
so at most one vertex of the path had degree one in the original
simple graph.

Consider adjacent ordinary labels both of original degree two.
Each occurrence of either is next to exactly one occurrence of the
other, since its two neighbor labels are distinct and different from
itself. This adjacency gives a bijection. Matched positions have
equal weights since neither is marked. All original degree-two
labels along a path therefore have the same sum. Including the
possible degree-one label contributes at most two distinct sums per
path. Finally add at most s exceptional sums. This proves the bound.

The argument allows any subset of components to be used, with
auxiliary positions carrying zero weight if desired. If an algorithm
takes at most d such component values in a fixed order and applies
an arbitrary common function, the number of different outputs is
at most (5s)^d for exactly d inputs, or (1+5s)^d with blank slots.
Thus a fixed number of component queries per answer does not avoid
the exponential bounds. An additional input-dependent decoder
using information beyond those values is a different model.

## 2. Periods and reversors

The [period spectrum](period-spectrum.md) supplies exp(Omega(n))
distinct primitive periods at one width for every sufficiently large
n. The component-sum claim follows directly. The same example with
a final singleton also works at every sufficiently large n with
a terminal one throughout. It still has a permanently silent prefix.

Suppose two involutions I and J satisfy A=JI on a finite set. Every
word in them lies in the form A^t or A^t I by cancellation. Also
I A I = A^(-1). Thus a joint component consists of one cycle of A
or two with the same period. Its size for period p is p or 2p, so
the number of distinct component sizes is at least half the number
of distinct periods. Piecewise translations or reflections describing
the two involutions give interval pairings with exactly their joint
components. This applies to the actual sweep and to conjugate copies.
In particular allowing arbitrary, even computationally costly, rank
and unrank operations cannot give a subexponential number of pieces
for the whole pair.

## 3. Erodible witnesses with the same temporal data

The following two [short table checks](test_interval_spectrum.py)
use the period-26 and period-64 families. Each has a fixed head and
concatenates letters by shifting the phases of their particle
histories. Read site 14, zero based, relative to the start of the
letter. There is no contribution from another letter. Earlier ranks
cannot get ahead of their own zero-based indices, and later ranks
can get back at most eight or fifteen sites respectively. The
shortest lengths here are 24 and 32. As the phase runs through a
whole cycle, the shift has no effect on a sum.

| Family | Letter | Length | Empty phases at site 14 | Mass sum there |
| --- | --- | ---: | ---: | ---: |
| [26](period26-code.md) | 0 | 47 | 19 | 10 |
| 26 | a | 24 | 7 | 32 |
| 26 | b | 46 | 23 | 4 |
| [64](period64-code.md) | 0 | 44 | 15 | 147 |
| 64 | 1 | 44 | 32 | 48 |
| 64 | a | 32 | 26 | 64 |

In each family choose a permutation of the three letters in the
table, independently for each of h groups. At the first differing
letter the starting site is common, so each of the two proposed
vectors distinguishes all 6^h messages. Each vector can even be
packed into one integer additive weight with base 2048 per site,
using that a lap has at most 64 phases and occupancy at most 16.
Total width and total phase shift depend only on letter counts.
The cited formulas therefore give the same entire terminal and
erasure-time histories across the messages.

At width n take the period-26 head of length 16. Use as many
117-site groups as possible while leaving at least 24 times 47
sites. Fill the remainder by letters of lengths 24 and 47. Coprimality
allows choosing the number of 47s from 0 through 23 by the residue
modulo 24. This works at every sufficiently large width.

For even n use the period-64 head of length 46 and choose an ending
of length two or four to leave a multiple of four. In units of
four use as many groups of size 30 as possible while leaving at
least 8 times 11 units. Fill those units with 8s and 11s, again
by residues. All these witnesses lie in the native alternating
sectors. Both constructions have h=Theta(n). Applying Section 1
proves the erodible claims.

Run `python3 -m unittest test_interval_spectrum test_period26_code test_period64_code`.
The tests also replay all six orders of each group with literal
sweeps and compare both the aggregate and the temporal observations.
