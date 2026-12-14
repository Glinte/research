# Requiring a change in amount and last site at the same tick

Use inverse packed time. On a positive transfer across cut l
record its amount F and the last site \(l+d\) of the entering
path. Count a previous transfers and d further transfers along
this path. Choose \(l<r\), and put \(e=\min(l+d,r-1)\).
For a radius b call the transfer eligible if \(a,d\ge b\).

A **conflict** between two intervals at a relative tick requires
eligible transfers in both, with
\[
                        F\ne F',\qquad e\ne e'.                 \tag{1}
\]
In particular at least one path stops strictly before \(r-1\).
The [width 49 example](rank-mask-centered.md#where-the-incoming-paths-stop)
shows the distinction between two separate inequalities and
their conjunction at one tick. We use both the
[endpoint replay](rank-mask-endings.md#replay-without-the-amounts)
and the [passage argument](rank-mask-passages.md).

## A necessary family on each strip

Assume sublinear mean log score of ordinary mask pairs at
distinct internal edges, but \(D=\max_h E(M_h,M_{h+1})\)
at least \(2^{\epsilon n}\) on a subsequence, for fixed
\(\epsilon>0\). There is \(c>0\) depending only on \(\epsilon\).
At these widths take an interval of at least cn left cuts l.
For every fixed b, all but \(o(n)\) cuts l of this interval
have the following property for some \(r>l+b\). Write
\(s=\lceil 2^{cn}\rceil\).

* There are at least s disjoint windows of equal length with
  identical observations of the masks
  \([l-b-3,l+b+1]\cup\{r\}\) and identical supports on
  \([l-b-1,l+b]\) away from the outermost ticks.
* Every two windows have a conflict at a common relative tick
  at least \(2n+3\) ticks from either end.
* Each window has at least s disjoint interior subintervals.
  For each subinterval there is a group of at least s of the
  windows, including this one, such that **every pair in the
  group** has a conflict inside this subinterval. The groups
  can change between subintervals. In particular every retained
  window has exponentially many different conflict positions
  against the rest of the family.

There is an extra distance condition. At every eligible tick
use either the tagged amount \((0,F)\) or the tagged last site
\((1,e)\), at will. Use a single blank symbol elsewhere.
Specify up to s such recordings per cut pair in advance, with
arbitrary choices at each occurrence, even using the rest of
the lap. The windows can be selected so that the words in any
two different windows, even using different recordings, have
edit distance at least s. Use unit insertions, deletions and
substitutions. This includes taking only amounts or only ending
sites on eligible ticks. The conflict conclusion does not assert
that each pair has s simultaneous conflicts.

The right cut can be taken within any sufficiently small
fixed fraction of n to the right of l, reducing c accordingly.
On an [open strip](rank-mask-open.md) in the rigid regime
there are no conflicts while all entering paths cross the strip.
Large edit distance of the amounts by itself cannot force (1).

## Why a conflict is necessary

Take an interval inside the common observations, with the
stated margins, and two windows agreeing on the initial row
of \([l,r)\) there. If there is no conflict on the interval,
all their masks on \([l,r]\) agree throughout the interval.

In fact the common supports determine whether an entry occurs
and is eligible. If it is ineligible, the short backward or
forward search in the endpoint replay gives the same size or
the same truncated last site in both copies. Otherwise the
absence of (1) means at least one of the two representations
agrees. Choose a common one for this tick. The tagged word so
chosen, the common observations and the initial row suffice
to replay all the masks in both copies. This argument allows
a different choice for every pair of windows.

## Many groups of compatible initial rows

Use the constants and construction in the
[common strip argument](rank-mask-passages.md#a-common-strip-in-many-windows).
Decrease \(\epsilon\) there as needed and write
\(Q=2^{\lfloor\epsilon n/128\rfloor},\,G=Q^{\epsilon/16}\).
Use the larger left mask bands here, still of fixed size. This
changes neither the cross-pair selection nor the alignment
argument. For one of two candidate cuts l, there are at least
\[
              2^{\epsilon n/2} Q^{-2} 2^{-o(n)}
\]
disjoint aligned windows with the common observations above,
including final support bits. The widths satisfy
\(\binom{n+r-l}{r-l}\le Q\). The observed time interval is
\([-4L,(Q+4)L)\) with \(L\ge Q(k+n+1)\), and each window has
at least G marked slots among
\[
                 [jL,(j+2)L),\qquad 0\le j<Q .
\]
A mark means the slot contains a first occurrence of a k-word
of the target masks \((M_h,M_{h+1})\), with \(l\le h<r\).
Thus the target words on the same slot number in any two
windows marked there must differ. The later mark would
otherwise occur in the earlier window. The same holds for
the whole interval \([0,(Q+1)L)\) in every pair of windows.

Fix the initial row at time zero relative to each window,
losing a factor of at most Q. By the replay argument every
remaining pair has a conflict. For a fixed slot number j,
a specified tagged word on that slot can occur in windows
marked there in at most Q ways, counting windows that use
**any** of the specified recordings. Indeed the starting row
of the slot has at most Q possibilities. At fixed row that
tagged word determines the target throughout the slot.

As in the [edit argument](rank-mask-passages.md#distance-on-the-remaining-current),
draw arrows from each window to every other window having
a marked slot whose word in some recording occurs in some
recording at a source slot displaced by at most Q ticks.
The outdegree is at most \(sQ(2Q+1)Q^2\), by choice of source
recording, source slot, displacement, destination slot and
destination row. Keep an independent set losing at most
one plus twice this factor. For sufficiently small c this
still leaves at least \(Q^{20}\) windows. Choosing at least
\(G/4\) marked slots spaced by four gives the claimed edit
distance, since fewer than s edits would copy one such slot
intact within the forbidden displacement.

Finally form groups by slot number j and the strip row at
its start, using just windows marked there. There are at most
\(Q^2\) groups. Repeatedly delete all windows in any nonempty
group with fewer than s remaining members. Each such group
can be used for deletion only once, so fewer than \(sQ^2\)
windows are lost. Each surviving window now belongs to a
group of size at least s at every one of its marked slots.
Within each group the replay argument forces a conflict for
each pair on that slot. Again select slots spaced by four.
This proves the claims for one of the candidate cuts. Any
positive fraction of failures would allow both candidates to
be taken from them, as in the passage proof.

## Allowing a predictor with memory

The conflict condition leads to a sufficient test with just one
number per cut besides the ordinary mask pair scores. Fix b as
above. On the full packed lap let a predictor at l have K states
and integer radius \(R\ge2n+2\). At each tick it sees the
following data within R ticks of that tick.

* The masks on edges \([l-b-3,l+b+1]\).
* The support bits on sites \([l-b-1,l+b]\).

At eligible transfers it predicts **either** the incoming
amount **or** the last occupied site. It chooses the field
itself and receives the correct value of that field after
prediction. Elsewhere there is no query. Its state update is a
fixed function of its state, its observations and the answer if
queried. There is one initial state for a run starting at the
packed root. Predictions and transitions may depend on n, b
and l, with no restriction on the size of their tables. They
must be the same functions at all ticks.

Let J count wrong answers, with a wrong tagged prediction
costing one regardless of the amount missed. Define
\[
             T_b(l)=\min\{K(R+1)+J\} .                          \tag{2}
\]
Minimize over all such predictors and radii. Use one outside
the valid band range \(b+4\le l\le n-b-1\).
Assuming sublinear mean log score of ordinary pairs,
\[
                     \inf_{b\ge0}\limsup_n
               \frac1n\mathbb E_l\log_2 T_b(l)=0                \tag{3}
\]
suffices for subexponential counting. The expectation is over
internal cuts. In particular a predictor can keep a short clock
or change which of the two answers it requests based on
earlier answers. It need not predict a single hidden amount
correctly on a section where it can predict every last site.
Only the existence of the predictors enters this argument.
The counting algorithm needs no tables or histories as input.

### Proof of the prediction test

Suppose \(D\ge2^{\epsilon n}\) along a subsequence and make the
[choice of cuts](rank-mask-endings.md#choosing-the-cuts) there
at sufficiently small fixed \(\eta>0\). For each fixed b the
intervals of candidate left cuts lie in the valid band range
at large n. For a good graph as there denote the two left
cuts by \(l_1,l_2\). We claim
\[
                       \max_j T_b(l_j)\ge 2^{\epsilon n/4}       \tag{4}
\]
for large n, with the exponent independent of b.

Choose minimizing predictors, take \(R_*\) the larger radius
and \(K_*\) the larger state count. For target k-factors, at most
\(k(J_1+J_2+1)\) starts either cross the root seam or see an
error of one of the predictors in the target. Count these
factors directly. For the others one needs the ordinary graph
neighborhood for a left band and the right mask, plus the
initial strip row, terminal support bits and one predictor
state. Use the neighborhood assignment at length
\(k+2R_*+2\). It gives the readings for a suitable left band
and right mask in at most
\((k+2R_*+2)\operatorname{poly}_b(F)\) ways, where
\(F=2^{o(n)}\) is the common ordinary bound. Choose the predictor
for this band. Terminal bits allow the backward support fill
through both margins. Eligibility is determined by the observed
supports, and every answer on the target interval is correct.
Thus we can run this predictor without an oracle and apply
the two-representation replay, truncating a predicted last
site to \(r-1\).

Both \(K_*\) and \(R_*+1\) are bounded by the larger budget.
Including the strip row and terminal support costs and dividing
by k now gives
\[
 D\le J_1+J_2+1+
       \operatorname{poly}_b(F)2^{2b+2}
        \binom{n+w+1}{w+1}\left(\max_j T_b(l_j)\right)^2 .
\]
The binomial cost is below \(2^{\epsilon n/4}\). Thus if both
budgets were below \(2^{\epsilon n/4}\), the right side would
be strictly smaller than \(2^{\epsilon n}\) at large n. This
proves (4).

If a positive fraction of both candidate intervals were
below that threshold, we could choose those two cuts and a
right mask giving a good graph, since the total failure
probability is \(o(1)\). Hence at least one of the two intervals
has all but \(o(n)\) cuts above threshold. This gives a uniform
positive lower bound for the limsup in (3), a contradiction.

### The case of one state

On the eligible ticks with a fixed observation, form a
bipartite multigraph. Each tick joins its amount and its last
site. The minimum number of errors there is the number of
edges minus the largest degree, by choosing the corresponding
field and value. This is also the least number of deletions
leaving no two conflicting edges, using the full last sites.
Indeed if two remaining edges have different amounts, they
must agree in last site, and every further edge must use that
same last site to intersect both.

The [table builder](rank_mask_conflicts.py) implements this
calculation for any choice of contexts. The [test](test_rank_mask_conflicts.py)
compares with exhaustive deletion on short lists. As a finite
example, give only the common phase modulo 21 for the 316
positive transfers in the two [width 49 windows](rank-mask-centered.md#where-the-incoming-paths-stop).
The minimum cost is 26 errors. This example uses a supplied
phase on two windows and makes no estimate of (2) on the lap.
