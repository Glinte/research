# Grouping erasure waits at comparable scales

Use the [reverse erasure records](rank-release-renewal.md) from
an arbitrary word v of nonnegative piles. A growth appends one
and applies the inverse sweep. A wait applies that sweep when
the terminal pile is zero. In paired units each operation is
done twice, testing both physical waits. We allow a wait at
empty as an identity when discussing initial padding. Use
\(\lambda=4\) per ordinary growth and \(\lambda=27/4\) per
paired growth. All logs are natural. Put
\[
                        a=1/(4\log 2).
\]

**Theorem.** For any \(0<c<a\), there is an integer C such
that for all sufficiently large b, all \(Cb\le m\le 2Cb\),
and all v, the number of records starting with growth, having
m growths and duration at most \(T=\lfloor\exp(c\log^2 b)\rfloor\)
is at most
\[
                         \lambda^m e^{-\log^2 b}.              \tag{1}
\]
The coefficient one on the saving can be made arbitrarily
large by increasing C. In particular with any fixed
\(0<c<a\) and \(\sqrt{c/a}<\theta<1\), the number having
n growths and duration at most \(\exp(c\log^2 n)\) is at most
\[
                         \lambda^n e^{-n^{1-\theta}}            \tag{2}
\]
for large n. Split at every \(C\lfloor n^\theta\rfloor\)
growths, attaching subsequent waits to their growth and
joining any short remainder to the last group. Apply (1)
with a coefficient strictly between \(c/\theta^2\) and a.
The starting word for each group is known given earlier ones.

These bounds also apply to fresh erasure from empty. Summing
the old fixed-duration estimate over all possible durations
of each group would require paying **two** factors of T,
one inside the renewal estimate and one for the sum. Even
using the [sharper pruning coefficient](rank-cover-pruning.md)
that way would give only \(c<a/2\) in (1). We use the
freedom to move a cut anywhere within a wait. This requires
a bound allowing an arbitrary number of initial waits.

## Fixed duration including initial waits

Let \(U_m(T)\) be the supremum of the counts at **one exact
duration** \(h\le T\), over h and starting words v, with initial
waits allowed. For \(m\ge1\),
\[
 \lambda^{-m} U_m(T)\le
 C_0 \min\left\{1,\ (T+1)
        \exp\big(-a\log^2 m+O(\log m\log\log m)\big)\right\}.   \tag{3}
\]
Interpret asymptotic errors at bounded sizes by increasing
the absolute constants.

Write \(E_j\) for the number of growth-first records from
empty with j growths and duration at most T, including
\(E_0=1\). Put \(E(z)=\sum E_j z^j\).
The [renewal estimate](rank-release-renewal.md#the-cost-of-a-long-block)
and the [exact erasure time bound](rank-completion-pruning.md)
give
\[
        E(1/\lambda)\le2-\eta,\qquad
        E_j\lambda^{-j}\le (T+1)
            \exp(-a\log^2 j+O(\log j\log\log j))
\]
for an absolute \(\eta>0\). Paired size j and time h mean
physical width \(2j\) and time \(2h\), which does not change
the coefficient a.

For a fixed starting word let s be the smaller of h and
the number of legal uninterrupted waits before the first
failure. During these s steps the old prefix evolves
independently even if some operations are growths. On each
physical input the last pile of this prefix is zero, so
the inverse boundary gate is idle. Thus the appended tail
runs a record from empty, padded on the left with waits.
The length s and the fresh record determine the padding.

* If \(s=h\), use one fresh record.
* If \(s<h\) and there was no growth in the first s steps,
  the next operation must be growth. The remaining duration
  and starting word are fixed. Apply the
  [completed block code](rank-release-renewal.md#encoding-completed-blocks).
* Otherwise the first s steps cost \(E_j\) for some \(j>0\),
  and the remaining steps use the same estimate recursively
  with \(m-j\) growths.

For the empty starting word use \(s=h\). The argument in paired
units stops **before** the pair containing the failed wait.
Thus coefficientwise
\[
 \sum_m U_m(T)z^m
     \ \preceq\ \frac{E(z)+z E(z)/(2-E(z))}{2-E(z)}.           \tag{4}
\]
Indeed the three cases cost \(E,\ z E/(2-E)\) and
\((E-1)\sum_m U_m z^m\) respectively. Use the same majorant
for all v and h before taking the supremum.

At \(1/\lambda\) the right side is bounded. For the other
bound in (3), expand the denominators as geometric series
in \(E-1\). More than \(K\log^2 m\) nonempty factors cost
\(O(e^{-2a\log^2 m})\) in normalized weight for sufficiently
large fixed K, even including the linear multiplicity from
the two denominators. Otherwise at least one factor has size
\(\Omega(m/\log^2 m)\). Use its displayed estimate, summing
over at most m possible sizes and all possible distinguished
factors. All other nonempty factors have normalized total
weight at most \(1-\eta\). This gives (3).
