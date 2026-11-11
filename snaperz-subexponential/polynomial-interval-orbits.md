# Polynomial-weight orbit counting, including the seven-cell clock

The interval-pairing counter now accepts piecewise integer-polynomial
vector weights of any explicitly supplied degree. Its work is polynomial
in the pairing count, number of weight pieces, dense coefficient-list
size, coefficient bit lengths and log N. Neither an interval nor an orbit
is enumerated, and the degree need not be a fixed constant.

This removes the weight-degree obstruction found in the
[seven-cell first-return channel](seven-cell-nested-channel.md). That
channel now compiles to five reflected interval pairings with quadratic
weights, even at arbitrarily large binary mass. Its
[proved continuation](seven-channel-followup.md) extends these edges to
connected paths with thirteen pairings and eighteen weight pieces.
Other seven-cell return edges still need construction; this is not a
complete seven-cell counter or a growing-width canonical algorithm.

Implementation: [polynomial_interval_orbits.py](polynomial_interval_orbits.py).
Native partial-return compiler: [seven_channel_intervals.py](seven_channel_intervals.py).
Connected-path compiler: [seven_channel_paths.py](seven_channel_paths.py).

## 1. Precisely what is extended

Agol, Hass and Thurston give polynomial orbit counting for explicit
interval isometries and its piecewise-constant weighted version
([primary paper, Theorems 12 and 16](https://arxiv.org/pdf/math/0205057)).
Our preceding [affine extension](affine-interval-orbits.md) changed only
weight transfers. The present extension preserves that pairing schedule
and the same cut-count argument. The source paper is not being cited as
already proving this polynomial-weight statement.

On each input interval, supply d polynomials of degree at most D,
as dense lists of integer coefficients in ascending monomial order.
Signed weights are permitted. Output intervals index internal orbit
labels, with a polynomial weight at each label. These labels need not
be original points. The output is compressed even when there are N
singleton orbits. Singleton markers select a requested orbit without
expanding that output.

The degree is measured by its explicit coefficient list. A monomial
whose exponent is supplied in binary without the intervening coefficients
is a different input format and is not covered by the claimed bound.

## 2. Folding polynomial weights without traversing residues

For a source interval [l,r] and representatives x in [a,a+t-1], put

    k0=ceil((l-x)/t),      k1=floor((r-x)/t).

Both k0 and k1 are constant between the residue cuts of l and r+1.
On any resulting interval, for p(x)=sum_(i=0)^D c_i x^i,

    sum_(k=k0)^k1 p(x+tk)
      = sum_(j=0)^D x^j sum_(i=j)^D
           c_i binomial(i,j) t^(i-j) S_(i-j)(k0,k1),       (1)

where S_h(u,v)=sum_(k=u)^v k^h. Empty sums are zero. Thus a folded
piece still has degree at most D. This is an exact identity of
polynomials throughout the representative interval, not interpolation.

All needed power sums use integer arithmetic. Define P_h(n) by
P_h(0)=0 and P_h(n+1)-P_h(n)=n^h for every integer n. Telescoping the
binomial identity gives

    P_h(n) = [n^(h+1) - sum_(j=0)^(h-1)
                            binomial(h+1,j) P_j(n)]/(h+1).

The divisions are exact, including at negative n, and
S_h(u,v)=P_h(v+1)-P_h(u). Computing all h<=D takes polynomial work
in D and the binary endpoints. No floating point, Bernoulli table,
or residue-sized loop is used.

Translations and reflections substitute x=sign*(y-shift) in the
polynomial. Horner substitution computes this with integer coefficients,
again preserving degree.

## 3. Piece count, coefficient length and termination

The cut positions in (1) are exactly those of an affine fold. In a
contiguous list of m source pieces there are m+1 shared endpoints,
not 2m independent cuts. Transferring a maximal pairing's range removes
its interior source cuts and transports each to at most one destination
or residue cut. Boundary cuts contribute at most four additional pieces.

Consequently a transfer increases the number of live pieces by at most
four, regardless of D. The implementation checks that bound and checks
that degree never increases. Static contractions preserve piecewise
polynomials and record compressed orbit labels.

Let B bound input coefficient bit lengths, k the initial pairing count,
m the initial weight-piece count, and s the number of pairing rounds.
After s rounds there are at most m+4s live pieces. Throughout the
algorithm all geometric coordinates, translations and period indices
have magnitude O(N). In one transfer or recoordination, coefficient
growth is bounded by a factor whose logarithm is

    O((D+1) log(N+2) + D log(D+2) + log(m+4s+1)).

This follows directly from (1), the power-sum bounds and the binomial
substitution formula. Thus coefficient bit lengths are polynomial in
B,D,log N,m and s. The unchanged pairing algorithm has polynomially
many rounds, so all arithmetic, piece management and output construction
have polynomial bit complexity in the stated input parameters.

The marker coordinate starts as a singleton constant one and zero
elsewhere. Every transfer preserves a single marked representative;
its polynomial remains constant on each piece. No polynomial root
finding is needed to select the marked orbit.

## 4. A native seven-cell compilation

At mass M, the proved source family is

    Y(q,A)=(1,2,0,2,4q,A,4),
    A=M-4q-9,       5<=q<=floor((M-28)/4).

There are five residue charts. On each, use consecutive source rank x
with q=q_0+5(x-lo). Then k=floor((A-14)/5) is affine with slope -4,
and a=A-5k is constant. The target state is

    (1,1,5k+12,4q,3,4,a-12).

Place each target chart in reverse order. The exact first-return edge
is then a reflection between equal-length source and target intervals.
Different residue charts have different a, so their target sets are
disjoint. Source and target sets are disjoint because their second
physical coordinates are respectively two and one.

Attach the polynomial vector

    ( k[q(M+12)+5]+4q+a+9,  5qk+4,  k(8q+2)+7,  1 )

to each source point and zero to its target. These coordinates are
ordinary elapsed time, terminal-one visits, head-one returns and edge
count. All have degree at most two. Constructing the five pairings and
at most ten weight pieces takes a bounded number of operations on
O(log(M+2))-bit integers. Below M=48 the family is empty.

The compiled graph contains only these proved native edges. Each of
its components represents one passage with its two endpoints. Its
weighted component sum is that passage's weight, **not** the period of
the full Snaperz orbit. The unmarked counter represents all Theta(M)
passage weights in at most five output polynomial pieces. This verifies
that the clock-degree problem is resolved while leaving missing-edge
coverage explicit.

The continuation compiler adds the next one or two genuine section returns
from every target above. The complete Y-to-W path has the original clock
plus (q-1)(M+12), terminal count plus 5(q-1), and head-one return count
plus 8(q-1). It ends at W=(1,1,5k+12,4,3,4q,a-12). Its thirteen pairings
and eighteen input weight pieces again produce at most five polynomial
output pieces. W's outgoing return is not supplied in this compiler;
the extended component sum is still a passage weight. The subsequent
[boundary-cycle theorem](seven-boundary-cycles.md) separately closes one
source residue class and gives its complete period and terminal count.

## 5. Verification and next construction target

Five polynomial-counter tests compare 1,200 seeded small pseudogroups
and their residue folds with explicit orbit sums, using signed weights
through degree seven. Other tests cover negative-index power sums,
coordinate changes, affine compatibility, binary gcd components and
reflections. A degree-32 test on a 1001-bit interval uses the independent
identity sum_(x=1)^N (x)_d = d! binomial(N+1,d+1), d>=1, where (x)_d
is the falling factorial. The d=0 sum is N.

Three compiler tests check every channel edge at masses 48--200,
validate source/target ranks and weights, and count 1001-bit mass
controls with five pairings and ten weight pieces. The original affine
and six-cell counter tests also pass after sharing the pairing engine.

Five continuation tests independently replay 320 first S returns, check
four unbounded symbolic identities, compile every native path at masses
48--150 and check a 1001-bit mass with thirteen pairings. The
[separate audit](polynomial_orbit_audit.py) and
[saved results](results/polynomial-interval-orbits.json) also test the
polynomial backend on complete native six-cell orbits. On a coupled
period-3657 orbit, ordinary gate replay yields the vector

    (sum gaps, sum gaps^2, sum gaps^3, terminal visits, return count)
      = (3657,81269,2201613,315,299).

The polynomial interval counter agrees exactly. A 1001-bit mass product
family has independent gap-moment formulas; the seven-cell controls check
fifteen marked path sums and the entire compressed output. Sixteen source
hashes record the implementation. The product and path controls use
independent formulas, not literal enormous-orbit replays.

The next mathematical task is a return construction covering the other
seven-cell section states, with its entire symbolic construction cost
bounded. More generally, the polynomial extension removes degree as an
obstacle only when degree, coefficient lists, number of pieces and their
construction remain controlled as width grows. It supplies no such
growing-width bound on its own.

```sh
python -m unittest test_polynomial_interval_orbits test_seven_channel_intervals \
    test_seven_channel_followup test_affine_interval_orbits test_six_interval_counter -q
python polynomial_orbit_audit.py
```
