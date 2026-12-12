# The exact best pair clock on a shared canonical window

Let \(n\ge16\), \(r=n\bmod16\), and \(Y_t=A^t O_n\) from all
ones. Consider real potentials \(h\) given by sums of arbitrary
functions of any two augmented cells. An augmented cell includes
its occupancy and prefix mass. The times in this note are all
on the packed orbit.

**Theorem.** The evaluation space on \(Y_0,\ldots,Y_{435}\)
has dimension 430 for \(r=0,1,2\), and 436 otherwise. Moreover
\[
 \min_h\sum_{t=0}^{434}(h(Y_{t+1})-h(Y_t)-1)^2 =
 \begin{cases}
  2185805369232/11198878543 & r=0,1,2,\\
  0 & 3\le r\le15 .
 \end{cases}
\]
The positive value is about 195.18. Even the much smaller budget
in the [robust certificate](robust-root-isolation.md) cannot be met
at these widths. Passing would force the score within Euclidean
distance \(1/4\) of all ones on this interval, and its distance
from the increments less than \(\sqrt{9/8}\). In fact the minimum
distance from the increments to all ones exceeds 13. This proof
uses only **canonical** residuals. An exact invariant score with
root value one must agree with the target on all these states as well.

At the remaining thirteen residues **arbitrary labels** on the
window can be interpolated exactly. Thus even a perfect clock fit
on hundreds of consecutive canonical phases can have very little
predictive content. For a lower bound involving all states and
larger groups of cells see [the interval-cover calculation](clock-locality.md).

**Boolean occupations behave differently.** For every \(n\ge16\)
no nonempty subset of \(Y_0,\ldots,Y_{434}\) can be removed from
the canonical set while preserving even raw pair stationarity.
The restriction to this window matters. For example the
[width-28 trade](canonical-trade.md) works later in the same orbit.

## 1. Six independent identities

Let \(B_t=A^tO_{16}\). During ticks 1 through 435 it ends in zero,
and the 436 states starting with tick zero are distinct. These facts
are checked by [the verifier](clock_window.py). Each boundary
gate is idle, so
\[
 Y_t=B_t^{\lfloor n/16\rfloor}\,\Vert\,A^t O_r .
\]
Take the empty word for \(r=0\). For \(r\le2\) the tail is
determined by the parity of the time. No source in the clock sum is
the packed root, by the first-cell check on \(B_t\).

Each row of the next table is a signed relation. Sum the values on
the left and subtract the values on the right.

| Positive times | Negative times |
|---|---|
|47, 71, 177, 203, 235, 301|35, 99, 103, 145, 169, 247|
|99, 103, 169, 335|71, 165, 203, 235|
|71, 203, 271, 337|101, 103, 169, 201|
|71, 203, 267, 365|103, 169, 233, 333|
|108, 140, 174, 374|244, 276, 310, 342|
|71, 177, 203, 379|103, 169, 247, 347|

Each row has a single time parity. Split its sixteen-cell words
at positions 8 and \(10+(t\bmod2)\), starting the indices at
zero. Within this row each of the three blocks has fixed mass,
and the two sides have identical joint histograms on any two whole
blocks. The check uses literal words and integer counts. Hence every
augmented pair cancels, even when drawn from different repetitions.
Extra dependence on the common time parity is harmless. The first
and last identities occur in the [earlier charge theorem](pair-charge-clock-obstruction.md).

For each residue form the zero-one indicator rows of all observed
augmented pair values at width \(16+r\) over the 436 columns.
Binary elimination gives ranks 430, 430, 430 and thirteen copies
of 436. These are lower bounds on the real ranks by nonzero minors.
Every repeated block only duplicates the first block up to fixed
prefix offsets. Hence the same ranks are available at all larger
widths of the same residue. For the first three residues the six
independent identities give the matching upper bounds.

## 2. Solving the least-squares problem

For each signed row \(u\) take \(v_j=\sum_{t=0}^j u_t\) for
\(0\le j<435\). Summation by parts makes \(v\) orthogonal to the
increment vector. Write \(V\) for the matrix of the six such vectors.
The Gram matrix \(G=VV^T\) has the six nonzero pivots checked by
rational elimination. This proves independence also for the original
rows. Since constant functions can be represented, differencing
loses just one dimension. Thus these are all constraints on the
increments. The squared projection of ones onto the row space is
\[
                   (V\mathbf1)^T G^{-1} (V\mathbf1).
\]
Exact evaluation gives the stated fraction. In the full-rank case
one can simply interpolate the labels \(t\).

## 3. Exhausting possible Boolean deletions

Write \(w_t\in\{0,1\}\) for a deletion indicator, zero outside
the 435 sources. The constraint on any tested function \(h\) is
\(\sum_{t=0}^{435}(w_t-w_{t-1})h(Y_t)=0\).
Its nonzero coefficients have alternating signs starting with plus.
Thus their unsigned support uniquely determines the coefficients.

Use only raw cell pairs of the first sixteen sites. Reducing the
constraints modulo two leaves a binary kernel of dimension 18.
The verifier traverses its \(2^{18}-1\) nonzero vectors by single
basis changes. For each, the prefix parity at each set bit assigns
its forced sign, and at least one integer histogram differs. This
eliminates every possible nonempty deletion within the window.
The augmented version has dimension six and gives the same answer.

Run `python3 -m unittest test_clock_window` for the six signed
relations, all residue ranks, rational optimum and Boolean search.
