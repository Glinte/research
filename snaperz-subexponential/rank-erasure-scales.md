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

The [weighted version](rank-erasure-weights.md) lets the margin
\(a-c\) shrink by taking cuts on several grids in one record.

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

## Rounding times inside gaps

Fix \(0<\delta<a-c\). Let \(D=\lceil e^{\delta\log^2 b}\rceil\),
so gaps of sizes 1 through T lie in a fixed number J of
bins \([D^i,D^{i+1})\) starting at \(i=0\). Choose K with
\[
                        K(a-c-\delta)>2c+1
\]
and take \(C=(2K+1)^J\).

Write the record as m positive gaps, each consisting of one
growth followed by all its subsequent waits up to the next
growth or the end. Group its first Cb gaps into C bundles
of b gaps each. Label each bundle by the bin of its maximum.

There are \(2K+1\) bundles with the same label and no strictly
higher label anywhere between them. Indeed if the highest
possible label occurs fewer than \(2K+1\) times, one of the
at most \(2K+1\) stretches avoiding it has length at least
\((2K+1)^{J-1}\). Induct on J. This proves the assertion,
including a missing top label.

Keep the first, third and so on through the last of these
bundles. Let G be the common integer lower bin endpoint.
In each kept bundle cut time at a multiple of G inside one
of its maximum gaps. A gap of size s permits s cuts, from
immediately after the growth through the end of the gap.
Thus \(s\ge G\) suffices. All times are in the chosen units.

Each of the K intervening pieces has at least b growths
because a complete unchosen bundle separates successive
chosen ones. It also satisfies
\[
        \text{duration a multiple of G},\qquad
        \text{duration}\le CbDG .
\]
In fact every gap touched is below DG. The two outer pieces
are allowed to have any length and any number of growths.

## Paying for the cuts

Give the common bin and the number of growths in each piece.
At fixed c these choices cost \(O(\log b)\) bits, since
\(K,C,J\) are constants and \(m\le 2Cb\). The two outer
durations cost at most \((T+1)^2\) choices together. Each
interior duration has at most CbD choices. The piece counts
and durations suffice, with no need to specify which bundles
or gaps were used. Decode in order using the preceding pieces
to set the next input word.

After normalization by \(\lambda^m\) the outer pieces at
prescribed durations cost a bounded factor by (3), including
zero growths. Each interior piece at prescribed duration costs
\[
                  \exp\big((c-a+o(1))\log^2 b\big)
\]
or less, again by (3). These pieces may start in the middle
of a wait, which is why the extension to initial padding
was needed. The total log cost after normalization is at most
\[
                (2c-K(a-c-\delta)+o(1))\log^2 b .
\]
This proves (1). Increasing K gives any fixed saving coefficient.

## Finite checks

The [tests](test_rank_erasure_scales.py) enumerate records through
seven operations from every word of up to four piles of sizes
zero through three, including empty. In both unit systems they
check the independent evolution through s, injectivity of the
recursive code at fixed input and duration, and the coefficient
bound (4), including records with initial waits.

For \(J=2,K=1,b=1,D=2\) the tests check selection and rounding
on all \(3^9\) gap lists, covering every binary label word.
Nested stretches with up to 2,401 bundles test repeated descent
past higher labels, larger grids and unused final gaps.

    python3 -m pytest -q test_rank_erasure_scales.py test_rank_release_renewal.py
