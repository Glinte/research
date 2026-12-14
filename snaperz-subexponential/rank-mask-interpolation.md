# Filling a missing collision mask from ordinary readings

On the inverse packed lap let \(S_i=[x_i>0]\) and
\(M_i=S_{i-1}S_i\). Use \(M_0=M_n=0\) and cyclic factor
score E, the maximum number of distinct length-k factors
divided by k. Set
\[
  F=\max\{E(M_i,M_j):1\le i<j<n,\ 2\le j-i\le6\},
\]
including one in the maximum.

**Theorem.** At every width
\[
             \max_{1\le h<n-1}E(M_h,M_{h+1})
                       \le\operatorname{poly}(F).
\]
Thus only ordinary pairs at distances two through six are
needed for the [two-mask counter](rank-local-pairs.md).
In particular \(\log F=o(n)\) suffices for subexponential
counting. The growth estimate remains open.

## A two-tick backward recurrence

Give \(S_l,M_l,M_{l+2}\) with \(0\le l\le n-2\). The
missing \(M_{l+1}\) follows from the support \(s=S_{l+1}\).
Write primes for inverse ticks. Then
\[
 s=
 \begin{cases}
  s'&S_l=0,\\
  M_{l+2}&S_l=1,\ s'=1,\\
  S_l'&S_l=1,\ s'=0,\ M_l=1,\\
  s''&S_l=1,\ s'=0,\ M_l=0.
 \end{cases}                                                     \tag{1}
\]
An empty left site leaves the next support unchanged.
With an occupied left site and \(s'=1\), a previously
occupied right site must have survived, requiring the
next site to be occupied. Conversely \(M_{l+2}=1\)
gives \(s=1\). On a hit \(M_l=1\), site l survives
exactly when \(s=1\). In the last case the
[inverse update](local-history.md#1-enough-local-information)
gives \(x'_l=1+x_l s\), and the vacant site at \(l+1\)
fills on the next step exactly when \(x'_l\ge2\).

Thus two terminal bits of s suffice for a whole factor,
given one extra tick of \(S_l\). The
[backward support scan](rank-mask-bidirectional.md#replaying-a-strip-from-the-right)
gets \(S_l\) from \(M_{l-2},M_{l-1},M_l\) with two earlier
ticks and one final bit. The same scan works at \(l=2\)
with exterior \(M_0=0\) by the
[drop test](rank-mask-marks.md#why-the-two-drops-work).
At \(l=1\) use \(S_1=M_1\) and at \(l=0\) use \(S_0=1\).
Consequently one can fill \(M_{l+1}\) from the three masks
ending at l and the mask at \(l+2\), with at most eight
possibilities and a two-tick margin on each side.

## The graph

For the target \((M_h,M_{h+1})\) take as vertices the
internal masks from \(h-5\) through \(h+3\), truncating at
the ends. Join vertices at distances two through six.

Only centers \(i\in\{h-1,h,h+1,h+2\}\) can lack either
target in their neighborhood. For every other center the
two distances to the targets are between two and six.
At one of these four centers, fill the missing internal
masks in this order as needed.

1. For \(M_{i-1}\), take \(l=i-2\) in (1). The three
   masks at \(i-4,i-3,i-2\) and the mask at i are all
   available, omitting exterior data as above.
2. For \(M_{i+1}\), take \(l=i\). The left triple now
   includes the mask filled in the first step. The right
   mask \(M_{i+2}\) is available.

The first step is only needed for \(i\ge2\) and the second
only for \(i\le h\). These restrictions keep every internal
query inside the graph. Every neighborhood therefore supplies
the target up to at most 64 choices with a four-tick margin.
Apply the [neighborhood lemma](rank-mask-bidirectional.md#a-bound-using-neighborhoods-in-a-graph)
to this graph of at most nine vertices. Widths below six
can be absorbed in the absolute constant.

The [tests](test_rank_mask_interpolation.py) check (1) on
Catalan cycles and run the complete neighborhood reconstruction
on packed laps, including the exterior conventions.

    python3 -m pytest -q test_rank_mask_interpolation.py
