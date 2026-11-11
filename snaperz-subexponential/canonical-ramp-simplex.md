# Exponentially many lattice points forced by the canonical inverse ramp

Every convex acceptance region containing the canonical orbit contains
at least **2^floor(n/3) distinct Catalan states**. A constructive proof
uses only floor(n/3) literal inverse sweeps and polynomial work per
lattice-point certificate. No growth assumption about the canonical
period is needed.

At even widths, intersecting with the native alternating-sector test
still leaves at least 2^(2 floor(n/10)) states. At least half of this
second explicit family is noncanonical when n>=10. The prefix color
rejects that half, so this is not an obstruction for chains including
all the previously developed nonconvex invariants.

This is a geometric detour. It rules out convex filtering followed by
enumeration of **every survivor**, not symbolic aggregation or every
possible use of convex optimization. It does not compute a return clock.

## 1. The actual inverse ramp is triangular

Let I=A^(-1) and R_n=(n,0,...,0). For 0<=j<n,

    W_j = I^j R_n = (u_j, n-j, 0^(n-j-1)),

where u_j has length and mass j and is independent of n. In particular,

    u_0=(),   u_(j+1)=I_(j+1)(u_j,1).

To prove this, apply the inverse sweep from the right. When j<n-1,
the rightmost nonzero coordinate n-j splits into (1,n-j-1); all gates
strictly to its right see zeros. The remaining gates apply I_(j+1)
to (u_j,1). Induction proves the formula. Appending one preserves the
Catalan domain, so each u_j is itself Catalan.

Thus W_j is supported in [0,j], has diagonal coordinate W_j[j]=n-j,
and has total mass n. Constructing W_0,...,W_d costs exactly d inverse
sweeps, d(n-1) local gates, and O(nd) stored coordinates. These are
genuine canonical states, whether or not the full orbit is short.

### A rejected shortcut

An initial proposal incorrectly substituted

    V_j=(1^j,n-j,0^(n-j-1)).

These form a classical [lecture hall simplex](https://math.mit.edu/~rstan/papers/lecturehall.pdf), but they are not
the inverse orbit: I^2(4,0,0,0)=(2,0,2,0), not (1,1,2,0).
Indeed (1,1,2,0) is absent from the width-four canonical orbit. The
inverse gates also update the earlier singleton pairs. Consequently
the proposed 2^(n-1) packed-composition bound and its prefix-color
strengthening are withdrawn. The proof below uses the actual W_j.

## 2. A triangular rounding construction

Set d=floor(n/3). The vertices W_0,...,W_d are affinely independent
because their coordinates 1,...,d form a triangular matrix with
diagonal n-1,...,n-d. We construct one integer point in their convex
hull for each bit word b=(b_1,...,b_d).

Work backwards from i=d to i=1. Given w_(i+1),...,w_d, set

    z_i = sum_(j=i+1)^d w_j W_j[i],
    x_i = ceil(z_i)+b_i,
    w_i = (x_i-z_i)/(n-i).

Finally set w_0=1-sum_(i=1)^d w_i, x_0=n-sum_(i=1)^d x_i,
and x_i=0 for i>d. Since 0<=ceil(z)-z<1,

    0 <= w_i < 2/(n-i),
    sum_(i=1)^d w_i < 2d/(n-d) <= 1.

For d=0 the construction is just R_n. Otherwise w_0>0 and all
weights are nonnegative. For each coordinate i>=1 the triangular
equations give x_i=sum_j w_j W_j[i]. The mass equality gives the
same identity at coordinate zero. Thus x is an integer convex
combination of canonical states, hence nonnegative and Catalan.

The encoding is injective: from x, triangular back-substitution
uniquely recovers the weights, then each b_i=x_i-ceil(z_i). This
proves the 2^d bound without enumerating the bit words.

Each certificate uses O(d^2) rational operations. All denominators
divide D=product_(i=1)^d(n-i): back-substitution introduces each
diagonal denominator at most once. Since coordinates and weights are
bounded, numerators and denominators have O(n log n) bits. Construction,
verification and decoding therefore all have polynomial bit complexity.
Writing all 2^d certificates would of course take exponential work.

## 3. Convex filters and exact membership

Let K_n be any convex subset of the real mass-n hyperplane containing
the whole canonical orbit. It contains conv{W_0,...,W_d}, so

    #(K_n intersect C_n) >= 2^floor(n/3).

This applies regardless of the description size or how the filter was
discovered. It covers arbitrary intersections of sound convex filters,
convex sublevel constraints on affine features, and convex lifts with
real auxiliary variables projected back to the state. Prefix heights
are affine, and the [parking odometer](ring-parking.md) equals those
heights on the Catalan domain, so these coordinates do not evade it.

If a randomized convex region contains the canonical orbit with
probability at least 1-epsilon, the bound holds with that probability.
If each of the d+1 vertices is individually accepted with probability
at least 1-delta, it holds with probability at least
max(0,1-(d+1)delta), by the union bound. No independence is needed.

Any algorithm that explicitly enumerates all survivors consequently
requires exp(Omega(n)) visits. This does not lower-bound algorithms
that aggregate survivors symbolically, use nonconvex/disjunctive
acceptance, integer auxiliary variables, or nonlinear feature maps.
An equality test for a convex function can itself be nonconvex. The
claim is about convex **acceptance regions**, not every convex function.

### An exact convex membership test is already impossible for n>=4

The first edge contains

    Y_n=(n-2,2,0^(n-2))
       =(1-2/(n-1)) W_0 + (2/(n-1)) W_1.

This is noncanonical, by the existing three-coordinate color chi=1.
For completeness, that color is the union of these prefix families:

    (1,b,c) with b>=2,c>=1;
    (a,0,c) with a>=3,c>=1;
    (a,b,c) with a>=2,b>=2,c>=0.

A forward sweep sends the first family to the second, the second
to the third, and the third to the first or third. Later gates keep
the required positivity of the third coordinate. This union is closed,
contains Y_n and excludes R_n. Thus Y_n cannot share R_n's cycle.
This reuses the [known color](cubic-boolean-invariants.md).

## 4. Exponential survivors even in the native sector

For even n use the same construction with d=2 floor(n/10). Instead
of rounding to the next integer, round to the next **odd** integer:

    o(z) = 1+2 ceil((z-1)/2),
    x_i=o(z_i)+2b_i,
    w_i=(x_i-z_i)/(n-i).

For z>=0, o(z) is positive and 0<=o(z)-z<2. Hence

    0<=w_i<4/(n-i),
    sum_i w_i < 4d/(n-d) <= 1.

The same proof gives 2^d distinct integer convex combinations. Every
x_i for 1<=i<=d is positive odd. Since n and d are even, x_0 is even;
it is positive because w_0>0. All later entries are zero. Therefore
the staggered pairs (x_1,x_2),... are odd/odd or zero/zero, and the
final coordinate is zero. These states lie in native sector S1.

If b_1=1, then x_1>=3 and x_0>=2, so chi=1. For n>=10 this supplies
at least 2^(d-1) explicitly noncanonical native survivors. Thus even
the false-positive count is exponential in this restricted model.
Adding the chi filter removes this half; no assertion is made for the
intersection with both prefix colors or the erasure-core invariant.

## Implementation and limits

`canonical_ramp_simplex.py` builds the actual ramp and constructs,
certifies and decodes the two families. `test_canonical_ramp_simplex.py`
checks gates in the opposite direction, exact affine reconstruction,
injectivity, native-sector membership, small full canonical orbits and
denominator bounds. It also preserves the failed lecture hall shortcut
as a regression counterexample.

The independent [audit](results/canonical-ramp-simplex.json) checks:

- All 27300 constructed points at widths 1--36 in the ordinary family
  and even widths 2--60 in the native family, including decoding and
  dense affine reconstruction. Of the native points, 5458 are certified
  foreign by their first input bit and chi=1.
- Every one of the 290511 Catalan states through width twelve, checking
  the known color, all supported simplex coordinates, and exact small
  canonical orbits (260 literal canonical sweeps in total).
- Six certificates at width 1000: three each from families with proved
  sizes 2^333 and 2^200. The largest observed weight uses 2598 bits.
  Only these six points are evaluated; the cardinalities follow from
  injectivity. The two vertex constructors use 533 inverse sweeps and
  532467 gates, charged separately from independent forward checks.

The JSON records seven source hashes. Six dedicated tests and eleven
related unittest tests pass. The additional existing pytest-based
arithmetic-family suite could not load because pytest is absent; no
claim is made that this separate suite ran.

This closes the convex-filter detour. The unresolved counting task is
still an exact transformation of long returns preserving endpoint,
elapsed time and terminal-one parity. No clock transformation follows
from this geometric result.
