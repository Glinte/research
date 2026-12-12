# A lower bound on local clock potentials, even with an unrestricted score

Take even \(n\ge4\). Let \(f\) be membership in the canonical orbit,
\(R\) the packed root, and \(A\) the ordinary sweep. An augmented cell
contains its occupancy and the prefix mass before it. In this note a
function of order \(k\) is a sum of arbitrary real functions of at most
\(k\) augmented cells per term. Neither the number of terms nor the
distances between cells are restricted. Each term can have its own
table and positions. There is also a time-window version below.

**Theorem.** For any static clock potential \(h\) of order \(k\ge1\),
\[
 D(h)=\sum_{x\ne R}\big(h(Ax)-h(x)-f(x)\big)^2\ \ge\ n-3-5k .
\]
An exact potential requires \(4k\ge n-2\). For a static score \(s\)
of order \(k\), the corresponding lower bound on \(\sum_x(s-f)^2\)
is \(n-3-3k\), with \(2k\ge n-2\) necessary for equality to zero.

In particular, even an **unrestricted score** cannot make a clock
of order \(o(n)\) pass either the [robust](robust-root-isolation.md)
or [invariant-score](invariant-score-counting.md) test. This addresses
the clock question in section 8 of the former. It complements the
[earlier obstruction on the score](local-score-obstruction.md).
These specific bounds concern certificates on the **full Catalan
domain**. A second bound applies when restricting to erodible states
of both prefix colors zero.

The proof yields stronger finite bounds. Some necessary interaction
orders from [the exact calculations](clock_locality.py) are

| Width | Robust score | Robust clock | Invariant-score clock | Exact clock |
|---:|---:|---:|---:|---:|
|16|6|3|3|4|
|28|11|5|6|7|
|50|20|10|10|12|
|64|25|13|13|16|
|100|38|20|21|25|
|256|94|52|53|64|

These are exclusions below the listed orders. There is no assertion
of attainability. A nonlinear function of the completed sum, a global
automaton, or a method requiring accuracy only within the unknown
canonical cycle has different hypotheses.

## 1. Independent heights along the packed trajectory

For \(1\le H\le n-2\) take the canonical ramp
\(A^{n-H}R=(H,1^{n-H},0^{H-1})\).
At each of the \(r=n-H-1\) cuts between two of the displayed ones,
independently increase the prefix mass by a bit. Equivalently, with
\(b_0=b_{r+1}=0\), use the word
\[
 Y=(H,\ (1+b_i-b_{i-1})_{i=1}^{r+1},\ 0^{H-1}).
\]
Every choice gives a Catalan state, since all occupancies stay
nonnegative and the cut surpluses only increase. All the cubes are
disjoint by their heads.

Each cube contains exactly one canonical state, the all-zero choice.
In fact the first change from the ramp increases an interior one
to two. The head determines which of the [two even sectors](defect-front.md)
would be required. The changed cell belongs to a tested pair. If it
is the left entry, a positive even value is forbidden. If it is the
right entry, the unchanged preceding one, or the odd head itself,
requires an odd value. Thus the first change alone excludes the state.
The endpoint and the head are never changed.

## 2. Causal intervals and a counting lemma

Write \(I=A^{-1}\), let \(S_i\) be the mass strictly before site \(i\),
and number sites from zero. The [inverse flux formula](crossing-duality.md)
makes each new \(S_i\) depend only on \(S_{i-1},S_i,S_{i+1}\),
with fixed exterior data. An augmented site \(i\) reads
\((S_i,S_{i+1})\). Consequently its **whole history** in
\(Y,IY,\ldots,I^T Y\) uses only the original prefix variables
in \([i-T,i+1+T]\). On a ramp cube this is a single interval of at
most \(d=2T+2\) free bits.

For a clock, allow a term to use all readings of its chosen sites
from time \(-a\) through \(b\) relative to its argument, with
\(a,b\ge0\). Put \(T=a+b+1\) and take \(Y=A^{b+1}x\).
Both \(h(Ax)\) and \(h(x)\) now use only the described histories.
For a score use \(T=a+b\) and \(Y=A^b x\).
Keep the cubes with \(r\ge\max(1,T)\).
No sampled state on those cubes is the root, since the ramp time
\(r+1\) exceeds \(T\), and all other vertices are foreign.
One may thus also supply the root indicator at each of these times.
The chosen time shift is common to the cubes, so the sets of
arguments \(x\) are disjoint.

An arbitrary term on a cube uses bits covered by at most \(k\)
intervals of length \(d\). Expand in the orthogonal characters
\((-1)^{\sum_{i\in U} b_i}\). A coefficient must vanish unless
\(U\) is covered by such intervals. This remains true under sums
and differences. At a singleton indicator all coefficients have
absolute value \(2^{-r}\). The **sum** of squared errors is thus at
least the fraction \(Q(r,d,k)\) of subsets needing more intervals.

There is an exact formula. If \(m=r-k(d-1)\le k\), set \(Q=0\).
Otherwise
\[
 Q(r,d,k)=2^{-m}\sum_{i=k+1}^{m}\binom mi .
\]
Read independent fair bits and greedily cover the first uncovered
one and the next \(d-1\) positions. This is optimal, since moving a
covering interval to start at that first one loses no required bit.
The unskipped symbols are again independent fair bits. By the time the
\((k+1)\)-st interval starts, exactly \(k(d-1)\) symbols have been
skipped. Thus such an interval starts by position \(r\) precisely when
at least \(k+1\) ones occur by trial \(m\) of the unskipped stream.

## 3. Total loss and its consequences

Both error sums have the lower bound
\[
 B(n,k,T)=\sum_{r=\max(1,T)}^{n-2} Q(r,2T+2,k).
\]
For \(k\ge1\) the skipped small dimensions contribute zero anyway.
The index \(Z\) of the \((k+1)\)-st greedy start has mean
\(2(k+1)+k(d-1)\), by the geometric waiting time of mean two.
The sum equals \(\mathbb E[(n-1-Z)_+]\), hence
\[
 B(n,k,T)\ge n-3-(2T+3)k .
\]
It vanishes only if \((2T+2)k\ge n-2\) when the largest cube is
retained. This includes the static clock and score cases.
The history version rules out \((1+a+b)k=o(n)\).

For the robust test, passing implies \(\|s-f\|_2\le1/4\) and
\(J=\sum_{x\ne R}(h(Ax)-h(x)-s(x))^2<9/8\). The triangle
inequality forces
\[
 D(h)<(\sqrt{9/8}+1/4)^2 .
\]
For the invariant-score test, \(s\) is one on the canonical cycle
and constant on each foreign cycle. On each foreign cycle its
inner product with \(hA-h\) vanishes by telescoping. Thus
\(J=D(h)+\|s-f\|_2^2\), forcing \(D(h)<1\).
These two comparisons and the robust score budget of \(1/16\)
give the table. The invariant-score identity is valid on every
invariant domain containing the root.

For scores alone, at any fixed width one can also use single Dyck
bits in place of augmented cells in the **static** case.
Indeed zero number \(j\) is at one-based bit index \(j+S_j\).
The baseline positions at variable cuts differ by two, and each
can move by at most one. A fixed Dyck bit thus depends on at most
one variable. Use \(Q(r,1,k)\) in the sum, giving the stronger
lower bound \(n-3-2k\) and exact requirement \(k\ge n-2\).

## 4. Erodible inputs with fixed colors

Here use two cubes of dimension \(r=n/2-2\). Form each aligned
pair as \((1+b,1-b)\), fixing the first two bits both to zero in
one cube and both to one in the other. The remaining bits are free.
Every state is a concatenation of roots and hence
[erodible](eroding-prefix-invariant.md). Both prefix colors equal
the root values, since the first four cells agree with \(O_n\) or
\(A O_n\), and these colors are invariant. The sector test leaves
only the all-equal bit strings. In the first cube an aligned
\((2,0)\) fails. In the second the first change from \((2,0)\)
to \((1,1)\) creates a staggered \((0,1)\).
Both surviving choices are canonical.

Now only alternate cut heights vary. This gives on the joint
promise, for \(0\le T\le n-3\), the lower bound
\[
                  2 Q(n/2-2,T+1,k) .
\]
No root is sampled since the two canonical times from the root are
\(n-1,n\), and \(A^jR\) has a larger head for \(j\le n-3\).
Thus one may include the two colors, core and root indicators
with all measurements. One may also fix a longer initial string
of \(g\) pairs instead of two, replacing the dimension by
\(n/2-g\). A sector flag is not generally constant and is outside
this result.

For the static clock with \(k\le(1/6-\epsilon)n\) at fixed
\(\epsilon>0\), this bound tends to two. Indeed the binomial
mean exceeds \(k\) by a linear amount and its variance is linear.
This exceeds both allowed squared clock errors. Thus the locality
obstruction persists on this smaller invariant domain.

Run `python3 -m unittest test_clock_locality` for direct checks of
the labels, inverse dependencies, small orbit intersections,
erodibility and the exact cover probabilities.
