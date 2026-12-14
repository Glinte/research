# The exact growth constant for the terminal atoms

For each h≥0 let V_h(m) count width-m Catalan words in which every
site is occupied at least once in inverse time 0,...,h. Set

    β = sup_h limsup_m V_h(m)^(1/m).

This is a fixed-horizon statistic. The [sorted activation theorem](peak-gap-moments.md#a-sorted-factorization-of-every-erodible-row)
gives the series V_h(t)=1/D_h(t), with D_h a polynomial of degree
at most h+1.

**Theorem.** The number a_n of directed [N atoms](terminal-atoms.md)
of width n on the full domain satisfies

    lim_n a_n^(1/n) = β,              2.622027 < β ≤ 4.

Each of the four classes given by internal or external, top or
lower has this same limit. In particular an algorithm constructing
all possible atoms explicitly cannot give a subexponential count.
This bound says nothing comparable about the distinct atoms of
the **one packed component**.

## A triangular activation condition

Let K_(m,u), m≥0 and u≥1, count Catalan words x of width m
where for each site i=1,...,m its occupancy is positive at least
once in

    A^1 x, ..., A^(m−i+u) x.

The first term includes the empty row with K_(0,u)=1. Then

    1 = sum_(m≥0) K_(m,u) t^m D_(m+u−1)(t).                  (1)

Moreover K_(m,u) is unchanged if we use inverse time 0 through
m−i+u−1 at each site.

To see this first let L_r(t) count Catalan words with the terminal
cell absent on r consecutive observations, counting empty too.
This gives the same series for either time orientation by taking
the state at the opposite end of the window. We have

    L_r(t) = C(t) D_(r−1)(t),

where C is the Catalan series. Indeed, look at inverse times
0,...,r−1 and split at the rightmost never occupied site,
using the empty prefix if all activate. The two sides evolve
independently throughout the observations. The suffix is covered,
so has mass at least its length by the first-deficit argument.
It is balanced by the Catalan condition. Conversely any such
silent prefix and covered suffix concatenate freely, giving
C=L_r V_(r−1).

Now give the sites the triangular deadlines. As in the
[rightmost miss proof](terminal-atoms.md#why-the-last-miss-works),
the suffix after the last miss is balanced and satisfies the
same rule at its own width m. The left prefix misses its terminal
through m+u observations. Any pair of this form works by boundary
silence. This also holds with the inverse deadlines since inverse
sweeps see the separating zero on their input. Summing by m
and dividing by C gives (1) in both cases. Since D_h(0)=1 this
determines each coefficient uniquely.

## Growth under a linear deadline

For u≥1 with u=O(m) we have

    K_(m,u) = β^(m+o(m)).

More precisely, uniformly for m≤n and 1≤u≤c n for fixed c,

    K_(m,u) ≤ β^m exp(O(n log log n / log n)).                (2)

Use the inverse version and split into the sorted activation
blocks. Each block has a height equal to its terminal's first
activation time. The block heights decrease weakly from left
to right. A block ending at position i must have height at
most m−i+u−1. This condition suffices as well, since interior
sites activate earlier and have looser deadlines.

Let R_h(t) count individual blocks of height h by width. Then
R_h(1/β)≤1. For 0<t<1/β the series 1/(1−R_h) converges since
every list of height-h blocks occurs in V_h. Pass to the limit
from below. Thus a given sorted list of heights admits at most
β^m words of total width m, by evaluating its product of block
series. This accounts for all possible block widths as well.

For heights below √n we have at most (n+1)^ceil(√n) multiplicity
lists. For larger heights, a block needs Ω(log n) sites since
the activation time is less than the number of Catalan states
at its width. There are at most O(n/log n) such blocks. Their
heights lie in [0,(1+c)n] and are sorted. The binomial count
of multisets gives exp(O(n log log n / log n)) possibilities,
proving (2).

For a lower bound fix h. Every word in V_h can be used after
adding h singletons on its right, meeting even the deadlines
with u=1. Here is why the limsup in the definition of β suffices
for a lower bound at **all** large widths. Among width-k words
of V_h fix the most frequent list of height multiplicities,
leaving at least V_h(k)/(k+1)^(h+1) choices. Take any number
of such words, concatenate the blocks in stable decreasing order
of height, and add at least h singletons to reach the desired
width. This is injective for a fixed copy count, since the
multiplicities recover each word from the sorted list. Use
floor((m−h)/k) copies, let m grow, then take the limsup in
k and supremum over h.

## Encoding the atoms and realizing the lower bounds

For an atom at width n take the read word P and count σ of
sweeps from the [direct read test](terminal-atoms.md#a-test-directly-on-the-read-label).
The word A^(−σ) P is counted by K_(|P|,λ−|P|). All these
parameters are O(n), with λ−|P|≥1. For example λ≤4n follows
from the physical gap bound. We can recover P with σ sweeps.
An external read labels exactly one vertex in its copy. An
internal one needs only i,j,s from the failure link because
the unused Y consists of i+j+s−2 zeros. There are only polynomially
many possibilities for these integers and the lengths. This
proves the upper bound by (2).

For the matching lower bounds choose any x counted by K_(m,1).

* Use x as an external read in either copy. A removed left prefix
  of length q would still be balanced at x and silent on its
  terminal for at least m−q+1 subsequent sweeps. This follows
  by subtracting the first σ=m_code+1 sweeps from the left
  budget λ−q. It would miss its deadline in x. No right
  removal is available. These atoms have width m+2+ℓ with ℓ
  the lower-copy bit.
* For an internal read use P=x || 1 if this has first positive
  forward terminal return one. Otherwise use P=x || 11, which
  does have that return because A x ends in one. Set s=0,
  i=1, j=m+3−|P|, and Y=0^(j−1). These are valid
  [failure coordinates](terminal-turns.md#why-these-are-complete-coordinates)
  of width m+5+ℓ. In recovering z the reverse erasure strips
  at least the appended ones, so every possible left removal
  has length q≤m. At P its terminal would still be silent for
  at least |P|−q+s+k'+j≥m−q+1 further ticks. The same balanced
  prefix in x would miss its deadline. Again the right side is
  already reduced. The first m entries of P recover x.

Both constructions work for all m, giving the asserted limits.

## Computing the diagonal counts

The [implementation](terminal_atom_growth.py) uses first returns
at smaller widths. For h≥0 the coefficient of t^k in

    C(t) (D_(h−1)(t) − D_h(t)),     D_(−1)=1,

counts terminal-one phases of width k whose first positive
inverse return is later than h. This follows by subtracting
the two zero-window counts. Over all terminal phases of width
k the total return time is at most the Catalan number C_k,
since the half-open return intervals are disjoint. Thus we can
construct all the required failure counts through any given
horizon at this width in poly(k,horizon) C_k work. Deconvolve
by C and telescope to obtain D.

To compute K_(m,u) for m≤n from (1), a term t^j D_(j+u−1)
only needs coefficients of degree at most min(n−j,j+u).
Hence the maximum required enumeration width is at most
min(n,floor((n+u)/2)). For fixed u this gives O(2^n poly(n))
bit work. The [deletion record recurrence](erasure-polynomials.md#a-triangular-truncation)
improves this to O(1.47^n poly(n)) for fixed u. Both algorithms
count diagonal covers. Selection of the packed orbit is open.

For a reproducible lower bound the coefficients of D_16,
constant first, are

    1, −1, −1, −2, −2, −7, −10, −30, −43, −75, −86, −97,
    −111, −114, −87, −53, −33, −11.

The polynomial is negative at 100/247, so V_16 has radius
strictly below 100/247. This proves β>2.47. The
[degree-21 calculation](erasure-polynomials.md#improving-the-atom-lower-bound)
uses D_20 to give β>2.5125. The
[forward and inverse calculation](erasure-join.md#a-bound-from-forty-observations)
uses D_39 to give β>2.622027. The Catalan bound
gives β≤4. Although the numerator counts before division by C
are nonnegative, **the differences of D need not be**. At degree
eleven D_(h−1)−D_h has coefficient −1 for h=242,...,245.

Run `python3 -m unittest test_terminal_atoms test_terminal_atom_growth`.
The tests check both versions of (1) on explicit words, compare
the denominators against an independent terminal cone compiler,
verify the signed example and test both injections. The degree-17
calculation is separate from the small automated checks.
