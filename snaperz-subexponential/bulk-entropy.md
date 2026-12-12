# Zero entropy below density one, and mixing transport above it

The infinite-line inverse Snaperz rule admits an exact symbolic shift
subsystem using only occupancies zero, one and two. It gives stationary
mixing laws with positive temporal entropy at every density strictly
between one and two. Changing the background occupancy gives such a law
at **every density rho>1**.

Conversely, every spatially ergodic, jointly space/time stationary law
with finite mean density **rho<1** has zero temporal entropy. This extends
the [geometric renewal theorem](bulk-renewal.md) without an independence
assumption. The [critical shift construction](critical-shift.md) now gives
positive temporal entropy also at rho=1. Above one we prove
existence of particular mixing laws, not an entropy claim for the
geometric product law.

These statements concern the infinite-line inverse rule. They neither
prove computational hardness nor supply a canonical pulse counter.

## 1. A symbolic shift inside the local rule

Let S denote left spatial shift, (Sx)_i=x_(i+1). The bulk time map is

    (I x)_i = x_i + f(x_(i-1),x_i) - f(x_i,x_(i+1)),
    f(a,b) = a[b=0] - [a>0].                            (1)

Fix an integer c>=2. Let h be any bi-infinite binary sequence in which
successive ones have distance at least three. Define

    x_i = c(1-h_i) - h_(i-1).                            (2)

Thus a one in h is a zero in x, followed by c-1; every remaining
coordinate is c. Equation (2) is an injective local coding, with
inverse h_i=[x_i=0]. Its image is a closed shift-invariant subsystem.

**Transport identity.** On this entire subsystem,

    I x = S x.                                          (3)

For a direct proof, substitute (2) into (1). The allowed h words have
h_i h_(i+1)=h_i h_(i+2)=0. In particular [x_i>0]=1-h_i, and

    f(x_i,x_(i+1)) = c h_(i+1) - 1 + h_i.

Indeed h_(i+1)=1 forces both h_i and h_(i-1) to be zero. Taking the
difference of these fluxes in (1) gives c(1-h_(i+1))-h_i=x_(i+1).
This proves (3) for every c and every admitted infinite sequence.

This is the constant-label case of the proved
[rigid-zero transport sector](ring-transport.md), now used as an exact
infinite symbolic subsystem. It is the binary shift forbidding 11 and
101, equivalently a gap shift with at least two zeroes between ones.
Renewal descriptions of gap shifts are standard; see, for example,
[Haydarov et al.](https://arxiv.org/abs/2606.17031). All identities and
entropy formulas needed here are proved directly below.

The restriction of I is invertible, with inverse S^-1. We do not need
a globally defined forward sweep on arbitrary infinite inputs. In
particular this subsystem has no consecutive zero occupancies, so the
older forward algorithm that searches for a 00 reset does not apply.

## 2. Explicit stationary laws and their entropy

Fix 0<alpha<1. Construct h by the following stationary three-state
Markov chain. State zero permits a free choice: emit one with probability
alpha and then force two zeroes; otherwise emit zero and remain free.
States one and two count the number of forced zeroes still to emit.
In state order (0,1,2), the transition matrix and stationary vector are

    P = [[1-alpha, 0, alpha],
         [1,       0,     0],
         [0,       1,     0]],

    pi = (1,alpha,alpha)/(1+2alpha).                     (4)

Direct multiplication gives pi P=pi. The chain is irreducible and has
a positive self-loop at zero, hence is mixing. The emitted binary
process and its injective occupancy coding are mixing as well. Equation
(3) makes the resulting occupancy law stationary and mixing in time,
as well as in space.

Equivalently the gaps between consecutive ones are independent with

    Pr(gap=g)=alpha(1-alpha)^(g-3),       g>=3.

Use the stationary version of that renewal process, not a process
conditioned to start at a one. Its one-density and mean occupancy are

    delta = alpha/(1+2alpha),
    rho   = c-(c+1)delta.                               (5)

Only a free state contributes conditional randomness. The previous two
binary symbols determine whether the next symbol is free or forced.
Thus, writing H_b(a)=-a log(a)-(1-a)log(1-a),

    h_mu(I)=h_mu(S)=H_b(alpha)/(1+2alpha)>0.              (6)

The encoding has a local inverse, so it preserves the entropy rate.
For example c=2 and alpha=1/2 give density 5/4 and temporal entropy
(log 2)/2 nats per sweep. This is an exact value, not a fitted estimate.

### Every supercritical density occurs

Given any real rho>1, choose c=floor(rho)+1, and put

    alpha=(c-rho)/(2rho-c+1).                            (7)

Then c>rho>(2c-1)/3, so 0<alpha<1; substituting into (5) recovers rho.
This proves existence at every requested density. For rational rho,
all parameters and finite-cylinder probabilities are exact rationals.

At the same density there also exists a spatially ergodic stationary
law with zero temporal entropy: take independent strictly positive
occupancies on floor(rho),ceil(rho), with the appropriate probabilities.
Every positive configuration is fixed pointwise by (1). At integer rho
use the constant configuration. Density above one therefore does not
determine temporal entropy by itself.

Our mixing laws are correlated and supported on the gap subsystem.
They do not establish mixing or positive entropy for the geometric
i.i.d. stationary law above density one.

There is also a positive-entropy law with zero mean mass current. The
flux identity from Section 1 gives E f=(c+1)delta-1=c-1-rho. Taking
c=3, alpha=1/2 gives rho=2, E f=0 and h_mu(I)=(log 2)/2. Zero mean
current alone therefore does not imply zero temporal entropy. This
does not contradict the bounded integrated-current theorem on finite
critical rings; this example is supercritical and infinite.

## 3. The exact topological entropy and finite rings

The gap shift has the unweighted adjacency matrix

    M = [[1,0,1], [1,0,0], [0,1,0]].

Its characteristic polynomial is lambda^3-lambda^2-1. The graph is
strongly connected and aperiodic. Counting admitted words by paths
gives exponential growth lambda^N, where lambda>1 is the unique
positive root. Equations (2)--(3) therefore give topological entropy

    h_top(I on this subsystem)=log lambda.               (8)

For a ring of width N>=1 the exact number of states in the subsystem
is a_N=trace(M^N). A cyclic binary word fixes its forced/free state at
each location by its preceding two bits, including the all-zero word,
so the path count has no multiplicity. In particular

    a_1=1, a_2=1, a_3=4,
    a_N=a_(N-1)+a_(N-3),        N>=4.                   (9)

Every primitive temporal period equals the primitive spatial period.
The word 0,(c-1),c^(N-2) has primitive period N for every N>=3 and
mass cN-c-1. These are periodic-boundary words, not balanced finite
Catalan states. The finite-ring version has no positive metric entropy;
(8) concerns the infinite subsystem.

## 4. Subcritical zero entropy without product inputs

Let mu be invariant under both S and I, spatially ergodic, and satisfy
E_mu x_0=rho<1. No temporal ergodicity or independence is assumed.
For a mu-typical x, form a two-sided walk with increments x_i-1.
Birkhoff's theorem gives drift rho-1<0: the walk tends to +infinity
to the left and -infinity to the right.

Its strict descending record steps exist in both directions and each
has occupancy zero. Consecutive record steps enclose a finite Catalan
word followed by a zero, exactly as in the earlier renewal proof.
Independence was used there for the block distribution, not for this
pathwise partition. Every such finite block evolves autonomously by
its ordinary inverse permutation. The separating zeroes and the record
partition remain fixed for all time.

Every finite spatial window consequently has a periodic complete time
history, with a random but finite period. To prove zero entropy without
assuming finite expected periods, let f be a finite-valued cylinder
observation with alphabet size b. Let E_K be the invariant event that
its full history has a period at most K. Then mu(E_K) tends to one.
There are at most sum_(j=1)^K b^j histories on E_K. A T-symbol name
therefore has entropy at most

    log 2 + log(sum_(j=1)^K b^j) + mu(E_K^c) T log b.

First divide by T and let T grow, then let K grow. The entropy rate of
every finite-valued cylinder observation is zero. Such observations
generate the configuration sigma-algebra, so h_mu(I)=0.

Spatial ergodicity cannot simply be dropped while retaining only the
unconditional mean bound. A mixture of one of our positive-entropy
laws and the all-zero point mass can have mean below one while still
having positive temporal entropy. More generally the zero-entropy proof
applies when the density on almost every spatial ergodic component is
below one.

## 5. Consequence for the research direction

There is a precise distinction across density one: every jointly
stationary spatially ergodic finite-mean law below it has zero temporal
entropy, whereas every density above it admits both zero-entropy and
mixing positive-entropy examples. The [critical shift](critical-shift.md) supplies a
positive-entropy example at equality.

Canonical finite states have mass equal to width; their deficient-ring
embedding has only one extra separator. The transport subsystem is
supercritical except for its periodic boundary case. Thus neither the
mixing construction nor the subcritical entropy proof solves their
long return clocks. Positive entropy is not a computational lower bound:
the transport subsystem itself has trivial exact powers by translation.

[bulk_entropy.py](bulk_entropy.py) implements rational Markov/cylinder
certificates, density parameters, the ring coding, and its transfer count.
The tests verify the local identity independently with inverse gates,
complete small ring counts, exact cylinder consistency and density
formulas. The general measure-theoretic statements use the proofs above.

A [critical-density follow-up](height-two-rings.md#5-consequence-for-stationary-bulk-laws)
handles stationary laws admitting a height lift in {0,1,2}: thirty
updates act as the identity almost surely, so their temporal entropy
is zero. This is a bounded-height assumption, not just density one;
the [record argument](critical-records.md) proves zero time entropy
for the critical geometric product law even with unbounded heights.

## 6. Verification

Five dedicated tests and all 36 related tests pass. The independent
[audit](results/bulk-entropy.json) examines all 131070 binary ring
candidates through width 16 and makes 4266 reference inverse-sweep
checks, including a 1001-bit background occupancy. It also checks
6141 exact cylinder certificates, 33 normalizations, 843 rational
density parameters, and all six admissible affine local cones.
The reference simulation cost is 173565 local inverse gates; it is
verification work, not part of the symbolic construction.

The report records six source hashes and an exact density-two,
zero-current control. Reproduce it from this directory with

```sh
python bulk_entropy_audit.py
python -m unittest test_bulk_entropy test_bulk_power test_bulk_renewal test_bulk_stationary test_ring_transport test_wave_prefix_color test_wave_arrival -q
```

These checks certify finite identities and the implementation. The
infinite-volume entropy conclusions follow from the arguments above,
not from extrapolating finite simulations.
