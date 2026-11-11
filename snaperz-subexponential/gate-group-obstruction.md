# Independent local gates force exponential linear feature dimension

**Result.** A shared exact linear representation of **every individual
Snaperz gate**, retaining either the root indicator or the terminal-one
bit on the Catalan domain, needs exp(Omega(n)) coordinates. This holds
over every field, permits an arbitrary nonlinear feature map and an
arbitrary nonlinear decoder, and assumes nothing about growth of the
canonical period p_n. Affine updates have the same exponential bound.

This is an obstruction for the actual Snaperz gates, rather than for an
unrelated family of oracle permutations. Its essential extra requirement
is compatibility with arbitrary gate schedules. It does **not** exclude
a small representation of the single prescribed full sweep, a
schedule-dependent encoding, or a nonlinear arithmetic return algorithm.
It gives no lower bound on the time required to compute p_n directly.

Write C_n for the Catalan set and c_n=|C_n|. Let p be the largest prime
at most n. For n>=5, the precise necessary bounds are

    linear dimension D >= c_p-1,
    affine dimension D >= c_p-2.                          (1)

For prime n>=5 the linear bound c_n-1 is sharp within this model.
By Bertrand's postulate p>n/2, so c_p=exp(Omega(n)).
There is no period enumeration, learned fit, or ETH assumption in (1).

## 1. The representation contract

Let g_i act at coordinates i,i+1 by

    (0,b) -> (0,b),
    (1,b) -> (b+1,0),
    (a,b) -> (a-1,b+1) for a>=2.

Each g_i permutes C_n. Suppose there are a field K, a map
phi:C_n -> K^D, and fixed K-linear operators M_i such that

    phi(g_i x) = M_i phi(x)       for every x in C_n and every i. (2)

The operators, features, and decoder may all depend on n. Neither the
features nor the decoder need be polynomial, continuous, or efficient.
Require that the decoder gives either [x=R_n] or x_(n-1) exactly on C_n.
The latter is the pre-sweep terminal-one observable.

Linearity of the **updates** is the restriction. The original occupancy
coordinates have nonlinear updates and are not a counterexample.
The matrices need not initially be invertible on all of K^D: their
restriction to the span of phi(C_n) is onto and hence invertible.

This contract implies exact evaluation under every finite gate word,
including words unrelated to the prescribed left-to-right sweep.
An algorithm only supporting that prescribed schedule has a weaker
contract and is outside the theorem.

## 2. The local gates act transitively on every Catalan set

For a fixed pair sum s and positive left entry, g_i cyclically decrements
the left entry through 1,...,s. The left-zero state, when admissible,
is fixed. This proves invertibility on each legal pair fibre.

There is a short constructive word taking any x in C_n to O_n=(1,...,1).
Process i=0,...,n-2. Earlier coordinates are now one. The Catalan
condition forces the current a=x_i>=1. Apply g_i exactly a-1 times.
Every one of these steps transfers one unit to the right, leaving the
current coordinate one. The last coordinate is one by mass conservation.

Thus the word has at most n-1 powered gates. Its expanded gate count is

    n(n-1)/2 - sum_i i*x_i <= n(n-1)/2.                    (3)

Every gate increases the displayed particle-position sum by one along
this word. Since all gates are invertible, any two Catalan states are
connected. The group Gamma_n=<g_0,...,g_(n-2)> is transitive.

Two immediate consequences clarify the domain requirement:

* A root-containing subset closed under all the gates is all of C_n.
* Any common autonomous factor retaining the unique root marker is
  injective: if two states have the same feature value, a gate word
  sending the first to R_n sends both to the same feature value; the
  other physical state remains distinct, contradicting the root decoder.

This last observation is a state-cardinality argument. The stronger
linear dimension statement requires the group calculation below.

## 3. At prime width the gate group contains the alternating group

**Theorem.** For every prime p>=5,

    Alt(C_p) <= Gamma_p <= Sym(C_p).                       (4)

Here C_p denotes the set of Catalan states, so the alternating group
has degree c_p, not degree p.

The first gate has one p-cycle

    Z = {(a,p-a,0,...,0): 1<=a<=p},

containing R_p. Every other g_0-cycle has length at most p-1, because
its pair mass is at most p-1. Put L=lcm(1,...,p-1) and choose

    e = L * (L^(-1) mod p).

Then c=g_0^e fixes every state outside Z and acts on Z exactly as g_0.
In particular c is a single p-cycle. This is a power of one **local
gate**, not a power of the full sweep A_p.

We now prove primitivity, rather than assuming it from transitivity.
Let B be a block containing R_p. Every g_i with i>=1 fixes R_p, so
it preserves B. If g_0 also preserves B, transitivity forces B=C_p.
Otherwise g_0^p(R_p)=R_p implies g_0^p B=B. Since p is prime, the
g_0-orbit of B consists of exactly p disjoint blocks.

As e=1 modulo p, c sends B to g_0 B, a different block. If B contained
any point outside Z, c would fix that point, forcing B and cB to
intersect. Therefore B is contained in Z. Its p disjoint c-translates
are also contained in the p-element set Z, so |B|=1. There is no
nontrivial block. This proves primitivity.

Jordan's classical theorem now applies: a primitive permutation group
containing a prime cycle with at least three fixed points contains the
alternating group. See [Jones, *Primitive permutation groups containing
a cycle*, Theorem 1.1](https://arxiv.org/pdf/1209.5169). We have c_p-p>=3
for p>=5, proving (4). We use the classical theorem, not the stronger
classification-based extension in that paper.

The isolated-cycle and primitivity arguments above are specific to these
Snaperz gates. The cited general permutation-group theorem is not new.
No claim that Gamma_n contains Alt(C_n) at every composite width is needed.

## 4. An elementary linear dimension lemma over every field

Let N>=5. Suppose N vectors v_1,...,v_N in K^D are not all equal, and
every even permutation of the indices is realizable by a linear map
on their span. Then

    dim span{v_i} >= N-1.                                (5)

**Proof.** The kernel of T:K^N -> K^D, T(e_i)=v_i, is invariant under
every even permutation. If it contains a nonconstant coefficient vector
a, choose a 3-cycle sigma with sigma*a != a. Then
w=sigma*a-a is a nonzero kernel vector supported on at most three indices.
Choose an index i with w_i!=0 and two indices j,k outside that support;
they exist because N>=5. For the 3-cycle tau=(i j k),

    tau*w-w = w_i*(e_j-e_i)

is also in the kernel. Dividing by w_i and moving this difference by
even permutations puts every e_b-e_a in the kernel. That would force
all v_i equal, a contradiction. Thus the kernel contains only constant
vectors and has dimension at most one. Rank-nullity proves (5).

This proof works in characteristic two or three as well as characteristic
zero. It uses no positivity, unitarity, or linear decoder. The induced
permutation-module kernel is what matters; arbitrary linear maps on the
ambient unused coordinates are irrelevant.

For prime width, (2) and (4) supply the even permutations, giving
D>=c_p-1 for every nonconstant encoding. Sharpness follows by taking
the images of the standard basis in K^(c_p)/span{(1,...,1)}. These images
are distinct since c_p>=3, and every gate acts linearly on this quotient.
Any exact state observable then has a decoder on that finite image.
This construction has exponential dimension and is not a fast algorithm.

## 5. A prime tail transfers the bound to every sufficiently large width

Fix n>=5 and its largest prime p<=n. If n>p, use the invariant subset

    X = { R_(n-p) || y : y in C_p } subset C_n;

if n=p, take X=C_p. Gates entirely inside the last p coordinates act
on X exactly as the width-p gates and leave the fixed prefix alone.
Their words realize the alternating action from (4) on X.

If the root marker is retained, Section 2 makes phi injective on C_n,
so its restriction to X is nonconstant. If the terminal-one bit is
retained, that restriction is nonconstant directly: the tails R_p and
O_p have different terminal bits. Apply (5) to the c_p feature vectors
indexed by X to obtain (1)'s linear bound.

Affine updates become linear by adjoining a constant coordinate. Hence
D+1>=c_p-1, giving the affine bound in (1). In characteristic zero,
centering the finite affine orbit gives the stronger D>=c_p-1, but the
weaker all-field bound already has the required asymptotic consequence.

Bertrand's postulate gives p>n/2. For example the elementary Catalan bound

    c_p >= 4^p / ((p+1)(2p+1))

makes (1) at least 2^n/poly(n)-O(1). Along prime widths its scale is
4^n/poly(n). Merely writing an explicit feature vector of that dimension
cannot take exp(o(n)) work. An implicit representation of exponentially
many coordinates is a different construction and must be evaluated on
its own merits.

## 6. Research consequence and verification

This closes small **shared linear local-gate models**, including models
with learned nonlinear features, nonlinear root/terminal decoders,
noncommuting matrices, and finite-field coefficients. The earlier
single-sweep rational-readout bounds depend on period factors; this
statement instead uses the much stronger requirement of representing
all local schedules and is independent of every measured p_n.

It does not close schedule-specific long-return transformations. A
candidate may retain the prescribed schedule, use nonlinear updates,
or compose counts without maintaining such a shared linear state. Those
are still substantive escapes, not implementations supplied here.
The canonical subexponential counting objective remains unresolved.

`gate_group.py` provides the constructive transitivity words, the exact
isolating exponent, finite block-system checks, the two-3-cycle linear
relation certificate, and the numerical lower bounds. Six tests check
these against literal gates, including every Catalan state through width
eight for transitivity and all basepoint block closures at widths 3,5,7.
An imprimitive cyclic-group control guards the block checker. Exact
relation controls exercise characteristic zero, two, three, and five.

```sh
python -m unittest test_gate_group
```

These finite checks verify the constructors and algebraic identities;
they do not substitute for the all-width proof or independently verify
Jordan's theorem. No canonical root orbit is traversed by these checks.

The reproducible audit additionally constructs the first-gate cycle
table on all 58,786 width-eleven Catalan states. It independently verifies
the isolated eleven-cycle using that literal permutation table. This is
explicitly paid finite verification, not a succinct permutation compiler.
Large-width dimension bounds are evaluated from Catalan numbers without
constructing any corresponding states. All enumerated states, local gate
checks, block-closure propagation, and linear-relation controls are
reported separately; these are operation counts, not bit-operation bounds.

```sh
python gate_group_audit.py > results/gate-group-obstruction.json
```
