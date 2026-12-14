# Pool a descent target once, regardless of the path

Use the families, predictions, A, E and R of the
[isolated cycle descent](rank-transfer-descent.md).
The period, midpoint bit and pulse count take deterministic

\[
                       \operatorname{poly}(n,R,A,1+E)
\]

bit work from n alone. In particular R can be constant. The
growth of the head factor ratio A and prediction cost E at
such a radius remains a separate question.

## A union bound over width and target site

Keep the target length k fixed. Write \(\mathcal W_{m,j}\)
for the **set** of length-k factors of \(W_j=(x_j,s_{j+1})\)
on the entire family at width m, with arbitrary cyclic repetition.
Put \(h=n+2R+2,\ L=k+2nh\). Then

\[
  |\mathcal W_{n,j_0}|\ \le\
  \sum_{m=1}^{n}\sum_{j=0}^{m-1}
       \big((j+1)A L+4j+j(2L+n+R)E\big).                    \tag{1}
\]

In fact the union of **all** the sets on the left across m and j
satisfies this bound.

Follow the [target proof](rank-transfer-descent.md#following-a-target-through-space)
on each pair \((m,j)\) separately. Keep every output word produced
without a stop in a selected child. This includes the words from
charged exceptional starts and all words made by suspending and
resuming within the same pair that ultimately avoid such a stop.
Call their set \(\mathcal B_{m,j}\). The ordinary transfer and
resumption estimates there give precisely

\[
       |\mathcal B_{m,j}|\le (j+1)A L+4j+j(2L+n+R)E .
\]

At a stop on a selected source starting at i with width c, the
target word itself belongs to \(\mathcal W_{c,j-i}\). No letters
change, no time extension is needed, and no tuple is part of the
target. The families have already pooled all the selected cycles.
In particular

\[
 \mathcal W_{m,j}\ \subseteq\
 \mathcal B_{m,j}\ \cup\
 \bigcup_{1\le i\le j,\ j-i<c<m} \mathcal W_{c,j-i}.
\]

The target index decreases strictly at every stop. Induction shows
that every word belongs to some \(\mathcal B_{c,r}\), with no
multiplicity for the paths reaching that pair. This proves (1).
The improvement relies on retaining the sets in the proof. A
numerical recurrence for their cardinalities alone can count the
same subproblem once for every path.

Since \(L/k\le 1+2nh\), dividing (1) by k bounds every required
factor ratio by a polynomial. Project to individual occupancies
and apply the [local history algorithm](local-history.md).
In particular no choice of predictors or enumeration of families
is required by the counting algorithm.
