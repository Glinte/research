# Rigid zero motion: a labelled exclusion sector of the ring rule

There is an exactly solvable sector of the ambient inverse ring dynamics.
Its zeros move left one cell per step, while adjusted occupancies behave
as labels exchanged with those zeros. This gives exact primitive periods,
large-time endpoints, first visits to occupancy one, and visit counts in
linear coordinate work, without constructing an orbit.

The sector is characterized completely below, rather than supplied as a
sufficient pattern. It has mass at least the width. At equal mass and
width its only nonconstant states are rotations of `(0,1,2)^q`. Thus it
does **not** contain the mass-N-1 embedding of canonical Catalan dynamics.
This is a structural detour, not a subexponential canonical counter.

With constant adjusted labels, the same local identity gives an
[infinite symbolic shift subsystem](bulk-entropy.md). Its stationary
mixing laws have positive temporal entropy at every density above one,
including a density-two example with zero mean mass current. Exact
translation makes this subsystem easy to fast-forward; its entropy is
not a lower bound on canonical counting complexity.

## 1. The sector and its converse

Write the ring rule as

    f(a,b) = a [b=0] - [a>0],
    F(x)_i = x_i + f(x_(i-1),x_i) - f(x_i,x_(i+1)).

Let H_i=[x_i=0]. The all-zero state and every strictly positive state
are fixed. For a state with both zero and positive coordinates, the
following are equivalent:

1. For every t>=0, the zero indicator of F^t(x) is H_(i+t).
2. Cyclic distances between successive zeros are at least three, and
   every positive coordinate has adjusted label

       c_i = x_i + H_(i-1) >= 2.                         (1)

In particular a singleton is allowed immediately after a zero, and
nowhere else. These conditions are recognized in O(N) coordinate work.

To prove sufficiency, consider a zero at i. Its preceding site has
occupancy a>=2, and the following site has occupancy b>=1. The separation
condition makes the simultaneous local changes

    (a,0,b) -> (0,a-1,b+1).                              (2)

Changes at different zeros are compatible, including when their distance
is exactly three. The adjusted label a moves right into the old zero;
the label b+1 at the following site stays there. All other labels stay
where they are. Thus zeros translate left, exchanging positions with
the preceding labels. Their gaps and the lower bound on labels persist.

For necessity, a maximal run of at least two zeros has a final zero
that remains zero, although translation requires it to become positive.
Zeros at distance two also fail immediately: the positive site between
them becomes one, whereas translation would require zero. This excludes
both cases (with the all-zero fixed point handled separately).

With gaps at least three, a violation of (1) is a singleton not following
a zero. Until a zero reaches it from the right, it remains unchanged;
other encounters obey (2). If the next zero is d cells to its right,
the required translation first fails at step d: that old zero receives
occupancy zero instead of a positive label minus one. Therefore the
first failure clock is precisely the minimum such d, or one when a
zero gap is less than three. Every excluded state has a witness within
N steps. Exclusion says nothing about eventual entry into the sector.

## 2. Exact connection with parallel exclusion

Treat zeros as particles moving left into empty sites, and positive
coordinates as empty sites carrying passive labels. Equation (2) is
exactly the parallel exclusion update restricted to this separated
sector. Reversing spatial orientation gives the usual traffic-rule
convention. The labels retain their cyclic order while particles move.

Rule 184 and its freely moving traffic phase are established objects;
see [Fuks, 1997](https://arxiv.org/abs/comp-gas/9703001). The specific
change of variables (1) and the Snaperz sector characterization are
proved here. This does not identify the full Snaperz map with rule 184,
or invoke an integrability theorem for states outside this sector.

Both the cyclic zero-gap word and the cyclic label word are conserved.
They are nonlocal invariants, different from the previously excluded
uniform finite-range additive invariants. They need not by themselves
classify a full orbit: the relative phases also matter.

## 3. Powers and the primitive temporal period

Let k be the number of zeros and m=N-k. List the labels at positive
positions in increasing spatial order as C=(C_0,...,C_(m-1)). Define

    a(t) = k floor(t/N) + sum_(0<=i<t mod N) H_i.          (3)

This is the number of zero crossings at the cut between N-1 and zero.
Each such crossing rotates the ordered label list right by one. Hence
at time t:

* the zero pattern is H_(i+t);
* the label list is rotate_right(C,a(t));
* subtract one from each label immediately following a zero.

These three operations reconstruct the full endpoint in O(N) work,
with arithmetic at the supplied time and occupancy bit lengths.

Let p be the primitive spatial period of H, d the primitive period of
C, and h=kp/N. The number h is an integer because H repeats in blocks
of p. A return requires t=qp. At such a time (3) gives a(t)=qh, so a
return occurs exactly when d divides qh. Thus the primitive period is

    P = p d / gcd(d,h).                                  (4)

In particular P divides N(N-k)/gcd(N,k). The worst order N(N-1) is
attained with one zero and a primitive label word. For instance
`(0,1,2,...,2,B)`, B>2, has period N(N-1) for every N>=3.
The proof establishes the primitive period, not only a return bound.

### Orbit membership is one congruence

Given a second state y of the same width, first match its zero pattern
to a left rotation of H. If possible, let r in {0,...,p-1} be the
unique matching phase. Match its adjusted label list to a right rotation
of C, with shift s modulo d. Failure of either necklace match excludes
orbit membership. The remaining possible times have the form r+pq,
and the necessary and sufficient condition is

    hq = s-a(r) (mod d).                                (8)

It is solvable exactly when gcd(h,d) divides the right-hand side.
After division, a modular inverse gives the least q in
{0,...,d/gcd(h,d)-1}, and hence the least nonnegative orbit time.
Linear period and rotation algorithms plus this congruence give O(N)
coordinate work and a logarithmic-size integer calculation.

Relative phase really matters. The two states

    x=(0,1,3,0,1,2,2,2),
    y=(0,1,2,0,2,2,2,2)

have the same zero pattern and label necklace but different orbits.
Here p=8, d=6, h=2, and the required label shift is odd. Both have
period 24. The implementation returns a negative membership result
without walking either orbit.

## 4. One-visits and first visits without replay

An occupancy equals one exactly when it follows a zero and its adjusted
label is two. Fix the observed cell j. There are k eligible time residues
r in {1,...,N}, specified by H_(j-1+r)=1. Let b_r be the label index at
cell j at time r, computed by (3) and the number of positive positions
before j. At times r+qN its label is

    C_((b_r-qk) mod m).                                  (5)

The permutation index -> index-k has gcd(m,k) cycles. Compile each cycle
once, storing prefix counts of labels equal to two and the distance to
the next such label. This uses O(m) entries. For a supplied time T,
sum the counts in (5) for

    0 <= q <= floor((T-r)/N)

over eligible r<=T. Whole cycles are handled by integer multiplication
and the remaining cyclic interval by two prefix lookups. This is O(N)
coordinate/arithmetic work after O(N) construction, independent of T
apart from its bit length. The minimum r+Nq over the stored next-hit
distances similarly gives the first positive visit, or certifies none.

The observation convention is times 1,...,T: the endpoint is included,
the source excluded. Parity is the resulting count modulo two. These
are ring observations; they are not automatically physical pulse data.

## 5. Counting the sector and its density restriction

With exactly k proper zeros, k>=1, their cyclic spacing requires 3k<=N.
The number of placements is

    N/k * binom(N-2k-1,k-1).

One way to count is to distinguish a zero, write each subsequent gap
as three plus a nonnegative surplus, and divide the N choices of the
distinguished position by the k choices of distinguished zero.

Mass M means sum C=M+k. Since m=N-k labels are at least two, their
total excess is E=M-2N+3k. If E>=0 the exact number of states is

    N/k * binom(N-2k-1,k-1) * binom(E+m-1,m-1);           (6)

otherwise it is zero. All-positive states contribute binom(M-1,N-1)
when M>=N; the all-zero state is counted separately at M=0.

Consequently M>=2N-3k>=N for every nontrivial member. Equality forces
3k=N, every gap three and every label two. At M=N the complete sector
therefore has size 1+3[N divisible by 3], counting the all-one fixed
point and the three phases of `(0,1,2)^(N/3)`.

## 6. Exact mean flux on these periodic orbits

The mean below uses the particular flux f displayed in Section 1.
It is averaged over time and ring edges. This qualification matters:
even a positive fixed state has flux -1 at each edge under this convention.

At each step, a label c just before a zero contributes c-1 to the
flux, while every other positive site contributes -1. Thus the total
flux is sum of crossing labels minus m. Over the labelled return time
N m/gcd(m,k), all labels return to their positions. Since they cannot
pass each other, every label makes the same number of full windings;
the Nk swaps per N steps show that each label is exchanged Nk/gcd(m,k)
times. Averaging gives

    mean_flux = (k(M+k) - (N-k)^2) / (N(N-k)).            (7)

For example `(0,1,2,2)` has period four and mean flux -1/4, whereas
`(0,1,3)` has period six and mean flux 1/6. The zero-current theorem
for geometric i.i.d. stationary laws does not extend to all invariant
measures: uniform measure on either of these finite cycles is stationary.

## 7. Implementation and scope

[ring_transport.py](ring_transport.py) implements recognition with an exact
first failure witness, the period formula, arbitrary-time endpoint and
observation queries, first visits, mean flux and shell counts. All stored
arrays are linear in explicit width. Large time and mass arithmetic is
charged separately through its actual bit lengths; no unit-cost claim
for unbounded integers is intended.

Six tests in [test_ring_transport.py](test_ring_transport.py) check the
recognizer and shell counts exhaustively on small mass shells, replay
complete cycles through an independent padded ordinary inverse sweep,
verify first visits, all query outputs and average flux, and exercise
binary times up to 10^120 and occupancies up to 10^80. Membership is
checked against every member of the same small shells, including
negative cases and the relative-phase counterexample above.

The [independent audit](results/ring-transport.json) checks every state
at widths 1--9 and masses 0 through N+4: 665,873 inputs. It certifies
661,908 exact first failure clocks, 1,955 transport states and 2,010
fixed states. Full replay verifies 3,965 primitive periods and mean
fluxes, 48,169 orbit-time queries, 59,144 endpoint/count/parity queries,
11,867 first visits and 600 shell-count formulas. Its reference uses
the middle copy of an ordinary inverse sweep on three copies, rather
than the production transport formulas. Source hashes and both query
and reference work are saved.

A separate query uses N=100,003, a label 10^120, and time
10^200+12,345. Its primitive period is 10,000,500,006. The query
constructs only linear arrays, scans N observation phases and makes
one progression-count query. The visit count is independently checked
by the one-zero residue formula: with Q=floor((T-2)/N)+1 opportunities,
exactly floor(Q/(N-1)) encounter the unique label different from two.
It does not construct the ten-billion-step orbit.

The closest previous work is the local ring formulation and its spatial
period invariant. The new ingredient is the adjusted label (1), which
conjugates this particular sector to a rotation system and supplies its
clock explicitly. The canonical obstruction here is a direct mass
calculation, not a failed fit or an assumed complexity hypothesis.
Understanding collisions outside the spacing condition would require
additional dynamics; this theorem supplies no collision closure.
