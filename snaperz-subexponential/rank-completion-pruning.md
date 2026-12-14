# A uniform bound on completion images and exact erasure times

On a Catalan row x let G sweep once and remove a terminal one
if present. Restrict to erodible rows of width n and write
\[
           H(x)=\min\{h:G^h x=\varnothing\},\qquad
           B(x)=A^{H(x)}x .
\]
The second expression is the [completion map](erasure-completion-counter.md).
Use either all erodible rows with \(\alpha=4\), or the two
even sectors together with \(\alpha=\sqrt{27/4}\). In this
note all logarithms are natural. Put
\[
       a=\frac1{4\log 2},\qquad
       L_n=\alpha^n\exp\big(-a\log^2 n+O(\log n\log\log n)\big)
\]
for large n.

**Theorem.** Across the whole chosen class at once,

* the number of different completion images is at most \(L_n\),
* **each** exact time h is attained by at most \(L_n\) rows,
* the number of rows with positive [erasure marginal](erasure-marginal-clock.md)
  is at most \(L_n\).

There is no bound required on the size of a time or the number
of ordinary laps an erasure can traverse. Thus for any finite
set of times D, at most \(|D|L_n\) inputs have time in D.
The bound also applies to the number of distinct completion
steps used by the packed counter. It does not bound the cost
of evaluating a single step.

## Forget the time of the witness

Keep all n sites and follow \(A^t x\) from \(t=0\) through
\(t=H(x)\). By [prefix coupling](eroding-prefix-invariant.md#2-prefix-coupling)
the shortened row is always a prefix of the full row. This
prefix has mass equal to its length and passes through every
length. At every such cut i below n, particle \(i+1\) is at
site i, its maximum possible position. Indeed there are exactly
i particles before site i and at least \(i+1\) through that site.
Thus the maxima have only unit increments.

The [pruning argument](rank-cover-pruning.md#extracting-separated-maxima)
now supplies a row \(z=A^t x\) with the separated simultaneous
maxima counted there. Its proof up to selecting and encoding
the row only uses the attainment of all the maxima. First
contact and the last cut are needed there to replay to a
cover endpoint. Here the number of choices of z is bounded
by \(L_n\) already before that replay.

Store just z and the surviving prefix length r at t. Then
\[
        h'=H(z[0,r))=H(x)-t,\qquad
        B(x)=A^{h'} z.
\]
Use time zero for the empty row. This proves the image bound,
since the factor \(n+1\) is absorbed into the error term.
At prescribed \(H(x)=h\), the same data recover x by applying
\(h-h'\) inverse sweeps to z. Equivalently, x is the h-step
predecessor of \(B(x)\). This proves the exact-time bound.

Finally, on each ordinary erodible cycle the lift
\(t\mapsto t+H(A^t x)\) is nondecreasing. Its increments
are the marginal weights and sum to the period. Its image
modulo the period has exactly as many elements as there are
positive increments, by [the completion argument](erasure-completion-counter.md#2-completion-phases-are-a-nondecreasing-map).
Sum over the disjoint cycles. This proves the last assertion.

The [checks](test_rank_completion_pruning.py) verify the prefix
length argument at every instant of all erodible starts through
width nine. They also compare the number of images with the
positive marginal count and test injectivity at each fixed time.
