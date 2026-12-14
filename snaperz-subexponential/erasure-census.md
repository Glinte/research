# Complete erasures and a failed Catalan bound

Write \(E_n\) for the number of erodible rows of width n and
\(E(z)=\sum E_n z^n\), with \(E_0=1\). Alternatively count by
pairs in the [staggered sector](paired-erasure-clocks.md), taking
width \(2n\) and measuring time in double sweeps. Use \(d=2\)
for single cells and \(d=3\) for pairs. The corresponding ambient
series satisfies \(C=1+zC^d\).

The [atom growth rate](terminal-atom-growth.md) also counts
[erasures by a nearly linear deadline](erasure-traffic.md).
The full series here allows arbitrarily long erasures. It would
give an upper bound on the growth with a deadline.

## A split that would imply a strict growth gap

Consider the coefficientwise inequality

\[
                       E \le 1 + z E^d.                       \tag{1}
\]

It holds in ordinary units through width **20** and fails at **21**.
The [ordinary census](results/erasure-census.csv) gives these
last coefficients.

| n | \(E_n\) | \([z^{n-1}]E^2\) | Erased by \(4n\) | Erased by \(64n\) |
|---:|---:|---:|---:|---:|
| 19 | 229188182 | 240309972 | 11736801 | 159955647 |
| 20 | 815752845 | 845706624 | 30162741 | 502409224 |
| 21 | 3028064036 | 2984768265 | 77577939 | 1567613366 |
| 22 | 11039624217 | 10821259408 | 199545463 | 4841353486 |

In the [paired census](results/erasure-census-paired.csv) (1)
holds through 18 pairs. At 18 there are 11032113342 erodible
rows against 15424313058 triples. No assertion is made for
larger widths.

Here is why (1) would have been useful. The first strict
inequality is a deficit \(b z^j\) with \((b,j)=(3,4)\) or
\((5,3)\), respectively. If (1) held throughout, the coefficient
recursion would majorize E by the solution
\(Y=1-bz^j+zY^d\) with constant term one. Its coefficients would
lie between those of E and C. At the ambient critical point
\(r=(d-1)^{d-1}/d^d\), \(Y(r)<C(r)\), since the coefficient
difference at j persists. Thus \(drY(r)^{d-1}<1\). At some
\(s>r\) there is still a positive solution y close to \(Y(r)\)
which exceeds the degree-j partial sum at s. Each successive
partial sum is bounded by \(1-bs^j+s y^d=y\) by nonnegativity.
This would give a strict exponential saving over the ambient
counts.

Equivalently, let P count nonempty shielded rows having no
nonempty proper shielded balanced prefix. A shielded row has
permanently empty last cell. The [first such prefix](eroding-prefix-invariant.md)
splits every nonerodible row uniquely into one P and an arbitrary
remaining row, so \(C-E=PC\). In the paired case balanced cuts
are even and separate two staggered rows. Thus

\[
             1+zE^d-E=P-zE(C^{d-1}-E^{d-1}).
\]

In ordinary units the candidate right-hand class to inject into
P is an erodible x and a nonerodible y with one new cell.
Putting x before the prime enclosing y fails even at width six.
With \(x=(1)\) and \(y=(3,0,1,0)\), the image
\((1,4,0,1,0,0)\) erases in 13 sweeps. The width-21 counts
exclude *every* such size-preserving injection.

## Reproducing the census

For an erodible x of size \(n-1\), put \(y=x\Vert 1\) and let
\(\tau\) be the first positive inverse time when y again has
terminal one. The rows \(I^j y\), \(1\le j\le\tau\), erase first
at time j and leave x then. Every erodible nonempty row occurs
once, since its first deletion determines x and j. In paired
units append 20, use \(I^2\), and return to suffix 20. The
[paired deletion rule](paired-erasure-clocks.md#2-a-closed-paired-erasure-map)
gives the identical partition. In either version the full time
is \(H(x)+j\).

The [program](erasure_census.cpp) uses a depth-first traversal
of this [record tree](rank-release-renewal.md#reversing-the-eroder)
and the [Dyck tape inverse](mass-kernel-tape.md). It takes
\(\sum_{k=1}^n E_k\) inverse steps in the chosen units and
\(O(n^2)\) bits of stack with linear-bit integers. At each
parent, precisely \(\min(\tau,\max(0,t-H(x)))\) children meet
deadline t. The columns give the size in units, \(E_n\), maximum
first gap, maximum full time and counts by seven inclusive
deadlines. The [tests](test_erasure_census.py) also use direct
forward sweeps on all rows at small widths.

    g++ -std=c++17 -O3 erasure_census.cpp -o /tmp/census
    /tmp/census 22 > results/erasure-census.csv
    /tmp/census 18 --paired > results/erasure-census-paired.csv

The first command after compilation uses 64-bit tapes. The second
needs compiler support for 128-bit integers. Through physical width
36 even the sum of *all* Catalan numbers through that width is
16176618251666906476, below \(2^{64}\). This bounds both counts
and complete times, since no pre-extinction row can repeat.
The implementation caps the physical width at 31 without wider
tapes. Enumeration becomes expensive well before either cap.
