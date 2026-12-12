# Reflected root extensions put deletion clocks on a shortest-path interval

Let x be any Catalan state of width m, k>=1, n=m+k. Append a root
of width k and apply the [contact reflection](reflection-bridge.md),

    Y_k(x) = K_n(x || R_k).

In the graph of individual particle gates let J_n be the shortest-path
interval between the all-one word O_n and the root R_n. Its nearest
point projection pi is the [median with these endpoints](rank-geometry.md).
Write H(x) for the time to erase x by G, possibly infinite.

**Theorem.** The following statements hold at every k.

* Y_k(x) belongs to J_n exactly when H(x)<n.
* If x and z are both erased before n, the distance from Y_k(x) to
  Y_k(z) is the sum of absolute differences of corresponding deletion
  times. This realizes the deletion clocks isometrically by particle
  moves on the interval.
* Even outside J_n, the single scalar
  L_k(x)=dist(O_n,pi Y_k(x)) retains the clocks. If t_k is the time
  of the k-th **nondeletion** of x, then

      L_(k+1)(x) - L_k(x) = t_k.                           (1)

  Continue the empty state with nondeletions forever. For any x,
  O(m^2) such scalar queries with binary k of O(m+1) bits determine
  every finite deletion time and the size of the surviving core.

The [implementation](orbit_lift_metric.py) includes the scalar
reduction, an exact constructor for Y_k with its final zeros
compressed, and a one-particle extension rule for K. The literal
constructor can still spend exponential time in m. The theorem
does not give a cheap scalar oracle or compute the canonical period.

## 1. A direct factorization including an incomplete erasure

Put ell(t)=|G^t x|, let b(t)=m-ell(t) count deletions, and put
a(t)=t-b(t). Stop at T=t_k, so a(T)=k and T<=n. Write

    d_0=0,    d_1,...,d_s for the deletions up to T,    d_(s+1)=T,
    s=T-k,    r=m-s=n-T,      v=G^T x.

Then the full factorization, even when x never erases, is

    Y_k(x) = K_r(v) || (d_(s+1)-d_s, ..., d_1-d_0) || 0^(k-1).    (2)

The reflection on the empty state is empty. The projection pi
replaces the first block K_r(v) by O_r without changing the others.

To prove (2), after t ordinary sweeps of x||R_k the retained prefix
is G^t x and the remaining tail is the [driven queue](queue-cycles.md)
of R_k receiving these deletion bits. For 0<=t<T its head contains

    k+b(t)-a(t)

units. Indeed a deletion input prepends a singleton which pulls the
head, increasing it by one. On a nondeletion the head decreases by
one, since before such a step staying in this range a(t)<=k-2.
At t=0 the formula is just the appended root.

In Y_k the site of rank n-t is sampled after t ordinary sweeps. For
t<T this rank belongs to the queue head since

    n-t = ell(t) + k-a(t).

Consequently its site is ell(t). Grouping equal sites gives the
positive block in (2). For t>=T the remaining samples concern only
the first r particles. At time T these are the balanced prefix v.
After u more sweeps their first r-u sites in rank order are still
the same as for the isolated v. This is the one-rank dependence
bound of [reverse erasure](reverse-erasure.md). Taking u=t-T gives
precisely the diagonal K_r(v).

If r>0 then v ends in zero by the last nondeletion. Its reflection
also ends in zero. Therefore Y_k has an internal gap before the
positive block and cannot be in J_n, whose states are positive
up to a final run of zeros. If r=0 it plainly lies in J_n. Having
r=0 is equivalent to H(x)<n because the last tick through T is a
nondeletion. For the projection statement, rank r+1 lies at site r
and has depth zero. Suffix minima in the depths therefore erase
the entire earlier depth profile, while the positive block gives
nondecreasing depths unchanged by projection.

## 2. Metric formulas

With one-based ranks, the projected depth at rank n-t is

    max(0, k-1-a(t)),                 0<=t<n.               (3)

For t<T this follows from its site ell(t). For t>=T the projected
depth is zero. On the interval all labels are constant shapes,
so distance is the sum of absolute coordinate differences of
depths, or equivalently of sites. In particular

    L_k(x) = sum_(j=1,...,k-1) t_j.

Indeed level j of the count of nondeletions has not yet been reached
at precisely the t_j times 0 through t_j-1. Summing (3) by these
levels proves (1).

More generally for x,z of equal width, the distance between their
projections is

    sum_(j=1,...,k-1) |t_j(x)-t_j(z)|.                    (4)

At each t count the levels reached by one of the two words and
not yet reached by the other. When both H values are below n,
the sites are exactly ell(t) for all 0<=t<n. Counting by deletion
levels instead of nondeletion levels proves the isometry claimed
in the theorem.

The distance from Y_k to J_n is the sum of depths of K_r(v). Thus
one may use two **unprojected** endpoint distances as the oracle
via the median identity

    2 L_k = binom(n,2) + dist(O_n,Y_k) - dist(R_n,Y_k).

## 3. Recovering a full list from scalar queries

At the k-th nondeletion the number of earlier deletions is
t_k-k. This is nondecreasing. All finite deletions occur by
4^m ticks, since at each width j any finite wait is at most
the j-th Catalan number, and the sum of these bounds for
1<=j<=m is below 4^m. For example C_j<=4^j/2 at j>=1.
Thus k=4^m suffices for the total number of deletions, whose
complement in m is the surviving core width.

For each i up to that total, binary search for the first k with
t_k-k>=i. The i-th deletion has exactly k-1 nondeletions before
it, so occurs at time i+k-1. Equation (1) evaluates each comparison.
All scalar answers have O(m+1) bits at these query sizes. Conversely
a supplied list gives (2)'s positive run lengths and the projection
by direct arithmetic. No residual cycle phase is needed for L_k.

## 4. Building the reflection by adjoining particles

There is also a local extension rule for the entire reflection,
independent of erasure. Append one rank at site p on or to the
right of the old last rank, increasing the width by one. For the
new word to be Catalan require p<=m. If z=K_m(x), pad z with a
zero. Take a single **inverse** sweep on sites 0 through p, then
add one unit at p. The result is K of the extended word.

Indeed in the extended orbit, for each old rank j its site after
m-j sweeps equals its site in z by the same rank dependence bound.
To obtain the next sample at m+1-j, update these old ranks in
decreasing j, leaving the new particle at p. The gate moving j
uses the already updated right neighbor at time m-j, and the
left neighbor at time m+1-j which is still its old sample. These
are just the descending rank gates on the old particles with
sentinel p, i.e. the inverse sweep through site p by the
[arbitrary-mass rank rule](overflow-clock.md). This proves the
extension formula, including ties at the right.

It follows that reading x by nondecreasing particle sites p
constructs K by repeated operations of this form. In particular,
on the first m+1 sites of a root extension, the first extra
particle gives E x||1 with E=I K and I=A^(-1). Every further
particle has the same p=m. The last site is now positive and
adding one there commutes with the inverse sweep. Hence

    Y_k(x) = Lambda^(k-1)(E x||1) || 0^(k-1),
    Lambda(w) = I(w + e_last).                             (5)

This identifies the [steady-input clock](forced-clock-latch.md)
inside an ordinary reflected word. Formula (2) describes every
intermediate duration as well as the eventual form.

The literal constructor uses G until t_k, skipping a suffix of
repeated cycles after detecting one. It stores visited words at
the current width, clears them at deletions, and applies K only
to the final residual. This costs poly(m+log k) times at most
min(m+k,4^(m+1)) literal iterations. Large k alone need not cause
a long wait, but the explicit prefix can still force one.

Run `python3 -m unittest test_orbit_lift_metric`. Tests check
reflection, projection, the steady-input identity and finite
differences through width six, all legal one-particle extensions
through width seven, the deletion isometry through width five,
and both erodible and shielded inputs at k=10^120.
