# Recurrent unit-increment encodings have a dimension-dependent period

**Application to Snaperz.** Suppose an autonomous map on a finite
k-coordinate integer box has unit increments and, through a fixed
readout, reproduces canonical root visits indefinitely. Then

    p_n divides lcm(1,...,k).                             (1)

Consequently k is at least the largest prime power dividing p_n. The
coordinate bounds may be arbitrarily large; increasing their precision
does not repair a failed divisibility condition. Updates and readouts may
be nonlinear, auxiliary state may persist, and a transient is allowed.

For example p_35=201661 is prime, so such a recurrent representation
needs at least 201661 coordinates. This is a restriction on a specified
representation class. It is not an exponential lower bound in n, and
does not rule out a one-shot fixed-point encoding of the answer.

## 1. Connection and novelty boundary

The newer [ARRIVAL paper](https://arxiv.org/html/2610.28241v1), Definition
5.3 and Theorem 1.2, studies maps whose adjacent input increment changes
the output by zero or one positive unit vector. Its solver finds a least
fixed point; it does not require those maps to replay the original
physical dynamics.

The period phenomenon is classical nonlinear Perron-Frobenius theory,
not a new general dynamics theorem. See Nussbaum, Scheutzow and Verduyn
Lunel, [Periodic points of nonexpansive maps and nonlinear generalizations
of the Perron-Frobenius theory](https://sites.math.rutgers.edu/~nussbaum/Pubs/scheutznusslunel1998.pdf),
Theorem A and the admissible-array periods in Section 1. Lemmens and van
Gaans also state the lcm restriction in the introduction to
[Periods of order-preserving nonexpansive maps on strictly convex normed
spaces](https://pure.tue.nl/ws/portalfiles/portal/3160878/560857.pdf).
Their stronger strictly-convex conclusions must not be applied to the
l1 norm. We only need the lcm restriction and give a finite-box proof
below, without a continuous-extension or zero-fixed-point assumption.

Relative to the existing Snaperz work, this applies a known theorem to
arbitrary nonlinear recurrent encodings satisfying unit increments.
It does not assume a linear latent model, affine register charges,
separated data and clock, or an additive queue-input interface. It is
different from claiming that an ARRIVAL guessing map is itself a
Snaperz simulator.

## 2. Finite-box period theorem

Let B=product_i {0,...,N_i}, with k>=1. Suppose F:B->B satisfies

    F(x+e_i)-F(x) belongs to {0,e_1,...,e_k}              (2)

on every legal adjacent pair. Then F is coordinatewise order preserving
and l1-nonexpansive: coordinate paths and the triangle inequality give
||F(x)-F(y)||_1 <= ||x-y||_1. Conversely these two properties imply
(2) for an integer-valued map. Every periodic point of F has primitive
period dividing lcm(1,...,k).

### A. A fixed interval contains all recurrent points

Iterating from the bottom of B gives an increasing sequence, and
iterating from the top gives a decreasing sequence. Both stabilize in
the finite box, at fixed points b and c respectively. Every periodic
point lies between them: compare with all phases of its cycle and
iterate these inequalities. The interval [b,c] is forward invariant.

For x in that interval, nonexpansiveness at b and at c gives

    sum_i(F_i(x)-b_i) <= sum_i(x_i-b_i),
    sum_i(c_i-F_i(x)) <= sum_i(c_i-x_i).

The two inequalities have opposite total-sum differences, so both are
equalities. Therefore F preserves coordinate sum throughout [b,c].
It need not preserve sum elsewhere in the original box.

### B. Recurrent points form a lattice on which F is an automorphism

Distances between periodic points are preserved: an inequality becoming
strict under one application could not return to equality after a common
multiple of their periods. Equal coordinate sums and equal l1 distance
imply

    sum min(Fx,Fy) = sum min(x,y),
    sum max(Fx,Fy) = sum max(x,y).

Monotonicity gives F(min(x,y))<=min(Fx,Fy). Both sides have the same
sum by part A and the displayed equality, hence they coincide. The
same reasoning applies to max. Repeating this equality around the
original cycles proves that min(x,y) and max(x,y) are periodic too.

Thus the finite set L of all periodic points is closed under coordinate
min and max. F restricts to a bijection preserving both, so it is a
lattice automorphism. This lattice is distributive because its operations
are inherited from a product of chains.

### C. Each irreducible orbit has at most k elements

An element j of a finite distributive lattice is join-irreducible when
it is not the bottom and has a unique largest element j_* strictly
below it. Choose a coordinate i(j) where j_i>(j_*)_i.

If j and h are incomparable join-irreducibles, they cannot have the same
chosen coordinate i. Their meet is strictly below each, so

    min(j_i,h_i) <= (j_*)_i < j_i,
    min(j_i,h_i) <= (h_*)_i < h_i.

These inequalities would force both h_i<j_i and j_i<h_i. Therefore any
antichain of join-irreducibles has at most k elements.

F permutes the join-irreducibles. Each orbit of that permutation is an
antichain: a strict comparison j<F^r(j) would, on iteration, give a
strict order cycle. Consequently every irreducible orbit has length at
most k. After lcm(1,...,k) iterations all irreducibles are fixed. Every
lattice element is a join of irreducibles below it, so all of L is fixed.
This proves the theorem. Neither the proof nor the bound depends on N_i.

## 3. Exact scope of the Snaperz consequence

Let z_(t+1)=F(z_t), and let h be any fixed readout of z_t. Suppose
h(z_t) is the canonical root indicator, possibly after a fixed warmup
or phase shift, for all subsequent times. A finite-box trajectory
eventually enters a cycle of some period q. Its output then has period
dividing q. The canonical root word has primitive period exactly p_n,
because the root occurs exactly once per canonical cycle. Hence

    p_n | q | lcm(1,...,k).

No injective state encoding or efficient readout is needed for this
necessary condition. An exact state simulator is included as a special
case. Any fixed composition of unit-increment maps remains a unit-
increment map, so a fixed repeated microstep schedule does not help.
Every internal clock coordinate is part of k.

The least k satisfying the divisibility condition is the largest prime
power in the factorization of p_n (take k=1 when p_n=1). It is only a
necessary condition; not every divisor of the lcm need be realizable at
that dimension.

This also rules out fixed-dimensional reusable pair-gate representations
over unbounded mass. The positive mass-m pair gate is an m-cycle. For
all masses through M, one map family with at most k coordinates therefore
needs k at least the largest power of two not exceeding M, which is
greater than M/2. This holds even if the map and bounds depend on m;
it concerns repeated exact gate reports, not a single gate application.

For k=o(n/log(n+1)), the weaker elementary estimate lcm(1,...,k)<=k!
already makes p_n=exp(o(n)). Thus a proved encoding at that dimension
would itself imply that direct canonical simulation is subexponential.
No such encoding or canonical period bound has been constructed here.

## 4. What remains outside the theorem

The ARRIVAL least-fixed-point algorithm uses a map on *guesses*, not an
indefinite replay of the source trajectory. A one-shot reduction to
that problem remains open and must establish its own unit-increment
property and exact readout. The theorem does not rule it out.

A halting finite-horizon trace is also different. In one coordinate,
F(x)=min(x+1,H) has unit increments and can label any supplied word on
its first H distinct states. It eventually stops at a fixed point, so
the recurrent theorem puts no period restriction on that finite word.
This observation supplies no efficient constructor for a hard word.

State-dependent return times can change the induced map's increment
property and need a separate proof. Time-dependent readouts, unbounded
clocks, and maps specified only on a non-lattice code subset likewise
do not meet the stated contract. Monotonicity alone is insufficient:
a four-bit monotone map can permute five weight-two states cyclically.
Nonexpansiveness alone is insufficient too: x->2-x on {0,1,2} has
period two in dimension one.

## 5. Verification

[unit_increment_periods.py](unit_increment_periods.py) supplies finite
audit utilities, not a fast verifier for an arbitrary succinct map.
[Seven tests](test_unit_increment_periods.py) exhaust all unit-increment
maps on four small boxes, check their recurrent lattices and irreducible
orbits, and test the distinctions above. The two-bit enumeration is
also compared against every unrestricted map on that box.

Run:

```sh
python -m unittest test_unit_increment_periods -v
python unit_increment_audit.py
```

The [fresh audit](results/unit-increment-period-obstruction.json) exhausts
2,303 maps on boxes with bounds (3), (1,1), (2,2), and (1,1,1). It
independently checks all pairwise distances and order relations, replays
each functional graph, and verifies the lattice proof's certificates.

Eight independently replayed canonical cycles and trial-division prime
certificates give the following finite constraints:

| n | p_n | Required k at least |
| --- | ---: | ---: |
| 3 | 5 | 5 |
| 5 | 13 | 13 |
| 16 | 466 | 233 |
| 21 | 1874 | 937 |
| 35 | 201661 | 201661 |
| 39 | 705972 | 58831 |
| 50 | 439822 | 219911 |
| 69 | 1125011 | 3187 |

These controls cost 2,474,824 literal sweeps. The periods are inputs to
the dimension calculation, obtained here by that explicitly charged
reference computation. Neither factoring an arbitrary large supplied
period efficiently nor constructing it from n is claimed. The table
does not establish asymptotic growth of canonical prime factors.

The original subexponential canonical counting objective remains open.
The result gives a concrete criterion for rejecting this recurrent
representation class and a connection to established nonlinear dynamics.
