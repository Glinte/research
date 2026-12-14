# A block with a simple total and a complicated reflected pair

The [block replay](rank-block-anchor.md) reads the particle
total S together with its reflection. Can local dynamics and
particle reflection alone bound this joint score from the score
of S on a single block?

**No, even on four sites at even width.** For every positive m
there is a cyclic strip with the following properties. Use
\(g(W)=\max_k \#\{\text{distinct length-k factors of W}\}/k\)
on one copy of the word with no wrapping.

* The strip obeys the inverse rule on six sites, with both
  exterior fluxes, alternating pair constraints and packed rank
  reflection on all seven cuts. Every cut attains zero surplus.
* On four of those sites the total S has \(g(S)=O(1)\).
  Looking at one half of the trajectory in isolation, many
  independent substitutions preserve the entire mass word
  there and the block piles at both ends.
* Both \(g(S(t),S(-t))\) and the score of the first pile of the
  block are \(\Omega(2^m)\).
* Every three-row window of the five prefix masses bounding
  and inside the block occurs on the actual width-22 packed
  lap, even with one more cut on the left and the time parity.

The construction uses open boundaries. A forced vacancy rules
out extending it one site farther right. The question for
packed laps, and the test using all blocks of a partition,
remain open.

## A six-tick change on the width-22 lap

Write \(P_j(t)\) for the mass before site j at inverse time t
starting from the packed root of width 22. Its period is
\(B=940\). Use cuts 11 through 17 and take the block
\([13,17)\), with \(S=P_{17}-P_{13}\).

On cuts 13 through 17 substitute ticks 519 through 525 for
ticks 723 through 729, matching the first tick of each range.
This keeps both endpoint rows on these cuts. Across the
seven ticks the block totals in both cases are
\[
                         1,2,3,4,5,6,2.
\]
At offset two the original piles are \((0,0,0,3)\), while the
substitution gives \((2,0,0,1)\). This strengthens the
[one-step ambiguity](rank-block-mass.md#at-even-widths-one-odd-length-is-enough)
by matching the ending piles and both boundary masses too.

Extend the substitution to the left by setting

| Cut | First tick | Replacement values |
|---|---:|---|
| 11 | 723 | 12, 12, 13, 14, 12, 12 |
| 12 | 724 | 13, 14, 14, 14, 13 |

Let Q be the resulting piece of B rows. For each cut j and
each threshold \(1\le h\le22\), take the change
\[
                 [Q_j(t)\ge h]-[P_j(t)\ge h]
\]
and add it at the **reflected** tick \(h-22-t\bmod B\)
of the same cut in a fresh copy of P. Call this new piece R.
All the reflected changes are on ticks 203 through 212.
Now use four pieces indexed by bits a and b,
\[
                   W_{ab}=P+a(Q-P)+b(R-P).
\]
The two changes have disjoint time ranges. By construction
the entire mass word S depends only on b. Two useful readings
from each piece are
\[
     S(205)=2+b,\qquad
     x_{13}(205)=1+b,\qquad x_{13}(725)=2a,
\]
where \(x_j=P_{j+1}-P_j\) with the piece's own prefix values.

## What survives concatenation

The [finite checks](test_rank_block_strip.py) start with
ordinary scalar sweeps and reverse the lap. For each piece
they check the following conditions on all 940 rows. Here
primes mean the next tick and the notation P now refers to
the piece under test.

* The cuts satisfy \(j\le P_j\le22\) with equality at the
  lower bound somewhere for each j. The piles are nonnegative.
* On each cut j from 11 through 17,
  \[
    F_j=P_j-P_j'=x_{j-1}[x_j=0]-[x_{j-1}>0].
  \]
  Subtraction proves the inverse update at all six sites.
  At even \(j+t\) the pair is \((0,\text{even})\) or
  \((\text{odd},\text{odd})\), and at odd \(j+t\) the
  prefix mass is even.
* At the open ends the exterior piles witness the transitions
  individually. Use \(x_{10}=F_{11}+1\) for positive
  \(F_{11}\), and otherwise one if either the present or
  previous flux there is negative, zero elsewhere. For
  \(x_{17}\) generate its [support](rank-column-flux.md)
  from \(F_{17}\), starting empty. A positive flux sets
  the next support to one, zero preserves it, and a negative
  flux sets it to the indicator that the next flux is
  negative. The support returns to zero. Use pile one when
  occupied, increased to two if the paired left pile is zero.
  The checks include \(P_{11}-x_{10}\ge10\) and
  \(P_{17}+x_{17}\le22\).
* The triples of consecutive rows on cuts 12 through 17 with
  starting parity all occur in P of the original packed lap.
  The displayed readings at ticks 205 and 725 also hold.

The first and last 32 rows are unchanged across all four
pieces, so all these tests hold across arbitrary joins.
For reflection, the finite check also verifies
\[
    [W_{ab,j}(t)\ge h]
        =[W_{ba,j}(h-22-t\bmod B)\ge h]
\]
for every j, t and h in range. Number the consecutive pieces
by integers i modulo their total number, starting piece i at
tick \(iB\). Place type \((b,a)\) at index \(-1-i\) opposite
each type \((a,b)\). For \(0\le t<B\) the global reflected
time \(h-22-(iB+t)\) belongs to that opposite piece whenever
\(-B\le h-22-t<0\). Otherwise the reflected entry is within
the unchanged end margins of a neighboring piece. Thus
[packed particle reflection](rank-clock-waves.md#one-comparison)
holds simultaneously at every cut.

## Two independent phases

Let \(p=2^m,\ q=p+1,\ N=pq+q\). On pieces
\(0\le i<N\) set
\[
                    a_i=[p\mid i],\qquad b_i=[q\mid i].
\]
Fill the other N pieces by the reflection rule above. Read
one lap of \(2NB\) ticks starting at zero. If desired take
ambient width \(n=22+2m\), increasing all cut indices and
prefix masses by \(2m\). All checks persist since j and
the added mass shift together and \(h-n\) is unchanged for
shifted thresholds. The new lower thresholds are always met.
In particular the length is \(\exp(O(n))\).

On either half S is a repetition of one B-letter piece with
one exceptional piece every d places, for d equal to p or q.
For a length k at least \(dB\), periodicity gives at most
\(dB\le k\) factors in that half. For shorter k, starts
missing exceptions give at most B factors. Starts meeting an
exception lie in at most \(k+B\) residue classes modulo \(dB\).
At most k further factors cross the join. This proves the
uniform bound on \(g(S)\).

Take length \(qB\) factors starting at \(iB\) for
\(0\le i<pq\). On each of the q whole pieces the joint
reading reveals b at tick 205 and a from the reflected
coordinate at tick \(B-205\). The first pile alone reveals
both bits as well. Each factor determines i modulo p and
modulo q from the locations of the ones. The periods are
coprime, so all \(pq\) factors are distinct, giving ratio
at least \(p/B\). Likewise, in the first half, holding b
fixed and varying a arbitrarily produces \(2^N\) different
block histories with the same S there. Reflect the second
half accordingly for this last claim.

## Why the open end matters

In a piece with \(a=1\), site 16 on ticks 722 through 727
has piles \(2,1,2,1,2,3\) and site 15 stays empty. The
inverse update forces site 17 to be empty at tick 722,
occupied at 723, empty at 724 and occupied at 725 and 726.
In any extension it receives just one particle at 723.
To drop immediately, site 18 must be empty at 723. Site 17
sends it nothing, then is empty itself, so site 18 stays
empty through 725. Site 17 again receives one at 725 and
must drop, contradicting its required occupation at 726.

    python3 -m unittest test_rank_block_strip
