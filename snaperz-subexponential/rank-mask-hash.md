# One bit per sampled strip and time

Choose any nonempty cyclic set of sample times on the inverse
packed lap, with gaps \(d_j=t_{j+1}-t_j\le B\). Take a grid of
cuts including 0 and n, of maximum spacing g. Call the region
between consecutive cuts \(l,r\) a strip. Use the collision
mask \(M_i\), reflected mask \(N_i(t)=M_i(-t)\), and rightward
flux \(F_i\) from [strip replay](rank-spread-edges.md#the-two-exterior-edges-of-a-strip).

For each strip independently consider either of these records
as a word X on **sample indices**, one letter per gap.
\[
 \begin{split}
     X(j)&=(d_j,(F_l,M_r)[t_j,t_{j+1})),\\
     X(j)&=(d_j,(M_l,N_l,M_r)[t_j,t_{j+1})).
 \end{split}
\]
The second can also be formed from just the
[clipped boundary neighborhoods](rank-mask-snapshots.md#enough-information-for-one-gap)
on each gap. Let \(H=8(2n+1)\). On each record study one bit
\[
                        Y(j)=h(X[j,j+9H)).
\]
Use any distribution of h with the
[window independence property](rank-charge-hash.md). The
same rule is used for all j. For instance encode a letter
by a gap field and B positions with unused positions set to
zero. Choose the [low-degree polynomial](rank-charge-hash.md#small-descriptions-of-the-binary-rule)
on the resulting window bits. The rule need not know the
period.

**Theorem.** For each strip let Q bound \(E(Y)\) on at least
a fraction \(2^{-n}\) of the rules, using one common bound Q.
The qualifying rules can differ between strips. Then
\[
         D_{\rm pair}\le 10H B(n+2)(n+1)
                                  \binom{n+g}{g} Q ,            \tag{1}
\]
where \(D_{\rm pair}\) is the maximum cyclic score of two
incident collision masks. In particular with \(g=o(n)\) and
\(\log B=o(n)\), subexponential Q suffices for deterministic
subexponential counting from n alone. The tests can use the
[visit gaps](rank-mask-head.md) directly, with \(B=n+450\),
and just \(O(\sqrt n)\) strips at \(g=\lceil\sqrt n\rceil\).

Indeed the sample period is at most \(4^n\). For each X the
probability of failing \(E(X)\le10H E(Y)\) is at most
\(2^{4n-H/2}=2^{-4n-4}\). Thus \(E(X)\le10H Q\) for each strip.
The [polynomial-size family](rank-charge-hash.md#small-descriptions-of-the-binary-rule)
with independent tables also works, since doubling the failure
bound still gives less than \(2^{-n}\).

To count k-words at a site, choose its strip. Start at the
sample preceding or equal to the first tick and read \(k+n+1\)
letters. There are at most B choices of initial offset, and
after it at least \(k+n\) ticks remain. The first record gives
left fluxes and right collisions directly. With the second,
the reflected mask and initial left prefix mass supply the
fluxes for k ticks by the emission rule. The prefix mass costs
at most \(n+1\) choices. The initial strip row costs at most
\(\binom{n+g}g\) choices, and now the entire strip and the
two target masks follow by replay. Count the sample words
by \((k+n+1) E(X)\), divide by k and use
\((k+n+1)/k\le n+2\). This proves (1).

One may equivalently use the maximum over strips of the
**mean** of \(\log_2(2E(Y))\) over h, requiring that maximum
to be \(o(n)\). Indeed Markov's inequality suffices in one
direction. In the other \(E(Y)\le9H E(X)\) always.

## What this changes

On the [one-edge test](rank-mask-head.md#one-edge-at-a-time-between-visits)
one may instead hash the single collision string record of
each edge, with the same window convention and probability
threshold. This bounds V there by \(10H Q\). That version
retains a hypothesis on head powers. Formula (1) avoids it
by including both boundaries of each strip.

A small binary alphabet at a single time gives no bound on
the longer factors. Here the overlapping windows are essential
to the proof. The result transfers the growth question from
whole strings to binary words with only polynomial loss for
polynomial B. It leaves the growth question open. The
[two-edge counter](rank-local-pairs.md) never draws a random
rule or simulates a lap to build the readings.

## A test on shorter windows

One can work well below the scale of \(2n+1\) samples even
when the sample period could be exponential. Keep the same
strip records and now take any integer H. For each strip let
Q bound its binary score on a fraction **greater** than
\(2^{2-H/4}\) of the rules with the stated independence.
Suppose
\[
                        6000H^2 Q^3 < 2^{H/8}.                  \tag{2}
\]
By the [branching argument](rank-charge-hash.md#a-bound-at-every-window-size)
there is a qualifying rule for which the left side bounds
\(\min\{E(X),2^{H/8}\}\). Hence \(E(X)\le6000H^2 Q^3\)
and we can replace \(10H Q\) in (1) by that quantity.
The scales and score thresholds may be chosen separately
for each strip if the final bound is maximized over them.

For instance take \(H=\lceil\sqrt n\rceil\) and
\(Q=2^{H/25}\). Then (2) holds for all sufficiently large n.
At the sixteen-zero visits with \(g=\lceil\sqrt n\rceil\),
the indicated fraction of low binary scores on each strip
would give a deterministic count in
\(2^{O(\sqrt n\log n)}\) bit work. The rates follow from
\(\log_2\binom{n+g}g=O(\sqrt n\log n)\) and the polynomial
dependence of the counter on \(n,D_{\rm pair}\).
This is a fixed quantitative target, still unproved.

More generally for a chosen sequence of strip records the
following are equivalent.

* \(\max_X \log_2(2E(X))=o(n)\).
* For some \(H=H(n)\to\infty\) with \(H=o(n)\), every strip
  has score at most \(2^{H/25}\) on more than \(2^{2-H/4}\)
  of its binary rules.

The reverse implication is (2). For the forward one, take H
to be the ceiling of the geometric mean of n and the maximum
log score. The log score is then \(o(H)\) uniformly, so
\(E(Y)\le9H E(X)\) gives the desired bound for **all** rules.
The unknown scale is used only in the analysis.
