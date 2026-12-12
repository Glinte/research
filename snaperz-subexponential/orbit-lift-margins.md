# A polynomial state bound for reversible filters with two visible margins

For every even width n and every q-state deterministic automaton on
the binary Dyck encoding whose two letters are permutations, assume

    n >= 320 q^4.

There is one canonical state and a family of at least
floor(n/(100 q^4)) distinct other states at width n on which the
automaton ends in the same state. **At most one of the family is
canonical.** All agree with the anchor on the following observations.

* The first floor(2n/25) and final floor(3n/50) physical occupancies.
* Erodibility, aligned even sector, both root colors zero, and
  inequality to the root.
* Membership in the [sixteen-cell suspension](section-prefix-recognizer.md)
  and its exact next-section clock.

Thus even on this joint promise, with the two margins available
to the output decoder, exact recognition requires **Omega(n^(1/4))
states**. The transition tables, start state and decoder can all
depend on n. The [constructor](orbit_lift_margins.py) computes the
anchor phase and a whole arithmetic progression of witnesses in
work polynomial in q+log n. Producing the physical words takes
linear additional work per output.

This gives a stronger state lower bound than the
[exponential collision family](orbit-lift-filters.md), which still
gives more false positives at fixed q. Neither bound applies to
arbitrary singular letter maps or to general counting algorithms.

## 1. Two ramps with a common anchor

Write R_d for the root of width d. For 1<=a<=d its forward ramp is

    L(d,a) = A^(a-1) R_d = (d-a+1, 1^(a-1), 0^(d-a)).

Use even c and h with

    12n/25 <= c <= n/2,       3c/8 <= h <= 5c/12.

Take the canonical anchor L(n,c) and define

    Y_h = L(n-2h,c-2h) || L(2h,c-h).

Both ramps of Y_h are aligned since their widths and second
parameters are even. The anchor and Y_h share c-2h>=c/6 initial
cells beginning with (n-c+1,1,1,...). The next cell differs,
so Y_h is distinct from the anchor and h can be recovered. The
last 3h-c>=c/8 entries are zero in both words. These imply
the stated margins. The common initial cells also determine the
colors and suspension clock, since c/6 exceeds seventeen.

Let H=n-2h. The root prefix evolves independently of its suffix
through H-2 forward sweeps. Thus

    Y_h = A^(c-2h-1) X_h,       X_h = R_H || A^h R_(2h).

The suffix of X_h reaches all ones after h-1 more sweeps. At time
H-1 every prefix rank reaches its zero-depth position, even though
the last singleton can then absorb suffix particles. This proves
erodibility by the [contact criterion](periodic-contact-transfer.md).

For the particle reflection D we have D R_(2h)=A^(2h-1) R_(2h)
and D A^h=A^(-h) D. Hence A D fixes the suffix of X_h. Since
H-1>=2h, the [isolated-head theorem](depth-surgery.md) applies.
Over the entire canonical lap there is at most one such X_h.
Indeed its putative phase is p_n/2+h. Two different parameters
would require the head to decrease two units per sweep on average.
This also bounds the number of canonical Y_h by one.

## 2. Four powers of q suffice

Let X and Z denote the automaton actions of the bits 1 and 0,
written on the right, and M=XZ. Starting from state s, put

    t=s X^n,         f=t Z^n.

Write the cycle lengths of the following five permutation actions
at the indicated points as

    alpha = ord_s(X),      beta = ord_t(M),      gamma = ord_t(Z),
    delta = ord_f(X),      epsilon = ord_f(M).

Each length is at most q. Also ord_f(Z)=gamma. Choose

    u = 6 lcm(alpha,beta,gamma,gcd(delta,epsilon)),
    c = u floor(n/(2u)).

Here u<=6 q^4. Thus c>n/2-u>=12n/25. For the parameters h impose

    h = 0       mod 2 beta,
    h = c       mod epsilon,
    h = c/3     mod lcm(gamma,delta).                       (1)

These residues are compatible. Both c and c/3 vanish modulo 2 beta.
The gcd of the last two moduli divides lcm(gamma,gcd(delta,epsilon))
and hence c/3. By the Chinese remainder theorem the joint condition
is a single residue modulo lcm(2 beta,epsilon,gamma,delta)<=2 q^4.
The interval [3c/8,5c/12] has length c/24>=n/50. This proves the
claimed family size. Using the gcd in u permits the contribution
of two potentially unrelated cycles at f without multiplying
all five lengths.

The binary action of L(d,a) is X^(d-a) M^a Z^(d-a). On the anchor,

    s X^(n-c) M^c Z^(n-c) = t Z^n = f.

On the first factor of Y_h the M exponent is c-2h instead, still
a multiple of beta. This gives f again. The second factor acts by

    X^(3h-c) M^(c-h) Z^(3h-c).

Each power fixes f separately by (1), proving the automaton claim.

Run `python3 -m unittest test_orbit_lift_margins`. The tests cover
every pair of permutations through q=3, symbolic bounds including
large widths and shared divisors, and actual words with independent
sweep, contact and reflection checks.
