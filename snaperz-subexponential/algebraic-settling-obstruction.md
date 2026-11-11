# Delayed settling obstructs uniform algebraic power models

The [stopped root-basin reduction](stopped-root-basin.md) turns a first
erasure time tau into a bit that is one for t<tau and zero thereafter.
This suggests computing that bit by powering a simpler algebraic update.
Two broad classes of such uniform models have a stronger obstruction
than the preceding recurring-period bound:

1. An algebraic automorphism with a fixed rational readout cannot produce
   any delayed permanent change, in any finite dimension or degree.
2. A monomial update on d nonzero real coordinates can produce such a
   change only by time d. A sharper bound is computable from the exponent
   matrix's nilpotent indices over Q and F_2.

The readout must be exact for every nonnegative integer time for the
same instance and the same model. A separate construction for one given
horizon is outside these results. Neither theorem gives a subexponential
counter or excludes arbitrary nonlinear, conditional, or irreversible
algorithms. In particular, the fixed quadratic noninvertible map in
Section 5 admits arbitrarily delayed timers when their clocks are supplied.

## 1. Algebraically invertible updates cannot hide an absorbing output

Let X be an affine variety over C, let F:X->X be an algebraic
automorphism, and put z_t=F^t(z_0). On affine space this includes every
polynomial update with a polynomial inverse, regardless of dimension,
degree, or coefficient size. Let g=N/H be a fixed rational readout,
where N,H are regular functions and H(z_t)!=0 at every visited point.

**Theorem A.** If g(z_t)=c for all sufficiently large t, then
g(z_t)=c for every t>=0.

**Proof.** In the Zariski topology put

    Z_j = closure {z_t : t>=j}.

These closed sets form a descending chain. The topology of an affine
variety is Noetherian, so the chain stabilizes. Since F is a
homeomorphism, Z_j=F^j(Z_0). If Z_j=Z_(j+1), applying F^(-j) gives
Z_0=Z_1, hence all the Z_j are equal.

The closed zero set of N-cH contains a sufficiently late tail and
therefore its closure Z_j=Z_0. It contains every z_t, and the nonzero
denominators give the conclusion. QED.

The only topological input is the descending-chain property of
[Noetherian spaces](https://stacks.math.columbia.edu/tag/0050), together
with Noetherianity of varieties of finite type over a field; see
[the Stacks Project's Noetherian scheme results](https://stacks.math.columbia.edu/tag/01OU).
No bound on the stabilization index of the closed-set chain is needed:
invertibility transports the equality all the way back to Z_0.
The much stronger orbit-intersection theorem of
[Bell](https://arxiv.org/abs/math/0501309) is compatible with this claim,
but is not needed for its proof.

Thus allowing nonlinear additions in a **polynomially invertible** lift
does not repair an absorbing readout. Extra coordinates recording
history, an infinite latent orbit, an arbitrarily high-degree decoder,
and a scalar time coordinate t->t+1 are all allowed by the theorem.
A scalar time coordinate helps only if the final decoder uses something
outside a fixed rational function, such as a comparison.

The theorem also says that an eventually periodic rational output is
periodic from time zero. Apply it to the rational function
g(F^m(z))-g(z), which is eventually zero when m is an eventual period.
This does not exclude a periodic canonical-orbit embedding; the new
obstruction concerns the proposed absorbing/settling computation.

## 2. Monomial models have only a dimension-sized settling transient

Consider the broader, possibly noninvertible update

    z_i(t+1)=c_i*product_j z_j(t)^B_ij,                       (1)

with B in Mat_d(Z), c_i and z_i(0) arbitrary nonzero reals, and the same
fixed rational-readout hypotheses. The coordinates remain nonzero.
For a matrix over a field define

    nu(B) = min {k>=0 : rank(B^k)=rank(B^(k+1))}.

This is the nilpotent index of its zero-eigenvalue part, with index zero
for an invertible matrix. Always nu(B)<=d. Set

    D_+ = nu_Q(B),
    D_pm = max(nu_Q(B), nu_F2(B mod 2)).                      (2)

**Theorem B.** If the readout becomes permanently c, then it already
equals c for all t>=D_pm. When the initial coordinates and constants
are positive, replace D_pm by D_+.

Consequently, if its first permanent constant time is tau, then

    tau <= D_pm <= d.                                        (3)

The bound is independent of the decoder's degree or circuit size and
does not require the latent state to settle. As with Theorem A, applying
the result to g(F^m(z))-g(z) bounds the preperiod of every eventually
periodic rational output by D_pm.

### Proof with the transient retained

The previous [monomial-readout proof](monomial-readout-obstruction.md#2-polynomial-zeros-on-a-positive-monomial-orbit)
reduces polynomial zeros on a positive monomial orbit to a finite union
of systems of monomial equalities. It uses the nondegenerate S-unit
finiteness theorem of
[Evertse, Schlickewei and Schmidt](https://arxiv.org/pdf/math/0409604).
Here we need the start of the guaranteed periodic part, rather than just
its eventual existence.

Write x_i(t)=|z_i(t)|. The multiplicative group Gamma generated by the
finitely many |z_i(0)| and |c_i| is a finitely generated free abelian
group. In any multiplicative basis its exponent vectors satisfy

    a_h(t+1)=B*a_h(t)+b_h.                                   (4)

Every scalar linear expression in these vectors is an affine linear
recurrence. Its nonzero roots lie among the eigenvalues of B and 1.
All zero-root contributions have disappeared by t=nu_Q(B). To see the
same index in the affine case, homogenize (4): its augmented matrix
has extra eigenvalue 1, while its generalized zero eigenspace lies in
the last-coordinate-zero subspace and has exactly B's zero Jordan part.

The signs satisfy s(t+1)=(B mod 2)s(t)+b over F_2. Its iterated images
are nested affine subspaces of dimensions rank(B^k). From
k=nu_F2(B mod 2) their sizes stabilize and the affine map is a
bijection on the stable image. Hence the sign vector is periodic from
that time, with some period v. In the positive case use v=1 throughout.

Let u be the torsion order of the group generated by the nonzero
eigenvalues of B, and let L=lcm(u,v). Fix a residue modulo L and start
at its first time t_0>=D_pm (or t_0>=D_+ in the positive case). Along
t=t_0+kL the sign vector is fixed and the exponent recurrences have no
zero roots. After combining coincident roots, their distinct-root
quotients are not roots of unity: any such quotient had order dividing u.

Apply the finite S-unit decomposition to the polynomial N-cH with this
fixed sign vector. Each resulting monomial equality on Gamma^d is a
finite collection of scalar exponent equalities. Along this residue
each scalar sequence is either identically zero for every k>=0 or has
only finitely many zeros, by the nondegenerate
[Skolem--Mahler--Lech statement](https://drops.dagstuhl.de/storage/00lipics/lipics-vol364-stacs2026/html/LIPIcs.STACS.2026.8/LIPIcs.STACS.2026.8.html).

Since N-cH vanishes for all sufficiently large k, some one of its
finitely many systems holds for infinitely many k. Every scalar
equality in that system must therefore be identically zero. The system
holds for **all** k>=0, including t_0. Applying this argument to every
residue gives N(z_t)-cH(z_t)=0 for every t>=D_pm. Nonzero denominators
finish the proof. QED.

The finiteness theorems are used only in this implication. No effective
Skolem solver, construction of Gamma's basis from real constants, or
enumeration of the S-unit solutions is asserted.

## 3. Consequences for the actual stopped and driven clock problems

For an erodible nonempty Catalan prefix u of width m, start the stopped
sweep at x=u||1 in width m+1. The root-tail identity proves

    (P^t x)_last = 1[t<tau],

where tau is its first forward erasure time. A uniform algebraic
automorphism/rational-readout model is impossible as soon as tau>0.
A uniform real monomial model requires at least tau coordinates.

If rational readouts recover the entire stopped state instead, let H
be its first root time. Every coordinate is permanently its root value
from H onward, and the full state differs from the root at H-1. Applying
Theorem B to each coordinate gives d>=H. Theorem A again excludes an
automorphism model for any nontrivial settling run.

The following inputs and times were independently verified in the
[stopped root-basin audit](results/stopped-root-basin.json). They are
reused here with that artifact's source hashes checked, not rediscovered
by a new simulation.

| Stopped width and entrance | First-event bit needs d>= | Full endpoint needs d>= |
| --- | ---: | ---: |
| 17, all ones | 436 | 451 |
| 35, canonical phase 6209 | 9869 | 10209 |
| 69, canonical phase 435426 | 254160 | 323103 |
| 33, all ones | 436 | 2323 |
| 65, all ones | 436 | 439773 |

The all-one state is on the ordinary canonical cycle at every width.
The other two listed entrances were found and checked on their complete
ordinary canonical laps. The conclusion is about their ensuing stopped
runs; it does not assert that the original canonical permutation settles.

There is also an inverse-clock application without a Boolean decoder.
For the driven inverse map K(z)=I(z+e_last), the proved
[capture identity](forced-clock-latch.md) gives

    (K^t(u||b))_last = b+min(t,tau_0(u)).

When tau_0(u) is finite and positive, this coordinate becomes permanently
b+tau_0(u) for the first time at tau_0(u). Its exact rational readout is
therefore impossible for an algebraic automorphism model and requires
d>=tau_0(u) for a real monomial model. Knowing that eventual constant
would compute the clock, so it cannot be supplied as free initialization.

These are bounds relative to actual elapsed clocks. They do not prove
that those clocks grow exponentially on an infinite family. They also
do not apply to a separately constructed representation for each queried
time, to only one final-horizon output, or to a model whose clock/readout
changes with the query. Such methods must still pay for that construction.

## 4. Sharp controls, including the binary transient

For any d>=1 the positive monomial map

    (z_0,...,z_(d-1)) -> (z_1,...,z_(d-1),1)

started at (2,...,2) has readout g=z_0-1 equal to 1[t<d]. Its exponent
matrix has zero Jordan index d. Thus the dimension bound in (3) is sharp.

The sign term in (2) cannot be omitted. Use

    (z_0,...,z_(d-1)) -> (z_1,...,z_(d-1),z_0^2)

from (-1,...,-1), with readout (1-z_0)/2. This again gives 1[t<d].
The exponent matrix is nonsingular over Q, but modulo two it is the
nilpotent shift of index d. All coordinates are nonzero throughout.

These controls are constructed from the **supplied** delay d and store
d coordinates. They establish sharpness, not a clock-computation method.

## 5. Escapes that must remain outside the theorem

**Only one finite horizon.** On the automorphism z->z+1, z_0=0, interpolate
a polynomial P through the prescribed values 1[t<tau] for 0<=t<=M,
where 1<=tau<=M. Its degree is at most M, and it fits this finite horizon
in one coordinate. At the next point,

    P(M+1)=(-1)^(M-tau+1)*binomial(M,tau-1) != 0.

Thus a perfect finite fit neither violates Theorem A nor certifies a
permanent change. The constructor was given tau and M; it has not
computed a Snaperz event. A comparison decoder 1[z<tau] would instead
give the permanent bit, but is not a rational function.

**An irreversible polynomial update.** Fix once and for all

    F(x,y)=(x+1,x*y).

For a supplied tau>=1 start at (1-tau,1). The y-coordinate is nonzero
for 0<=t<tau and zero for every t>=tau. Interpolate a polynomial Q of
degree at most tau-1 with Q(x_t)=1/y_t at the tau earlier points.
Then g(x,y)=y*Q(x) is exactly 1[t<tau] for every t>=0.

This is a two-coordinate quadratic polynomial update and a polynomial
decoder, with an arbitrarily long delay. Its collapse at x=0 prevents
it from having a polynomial inverse. Both the initial state and the
interpolation are built using the supplied clock, so this is an escape
control, not a fast clock constructor. It shows why the result cannot
be promoted to an obstruction for all polynomial dynamics.

Arbitrary complex monomial coordinates also need separate treatment:
z->z^2 can erase a primitive 2^k-th root-of-unity phase after k steps in
one coordinate. The real-coordinate hypothesis limits torsion to signs.
This example concerns settling of z itself, so it needs no complex
interpolation or equality-test decoder.

## 6. Checks and research decision

`algebraic_settling.py` computes the two exact rank-stabilization indices
with a dimension cap of 32, simulates the sharp controls using rational
arithmetic, and implements the finite-horizon and irreversible escapes.
The tests enumerate every affine binary orbit in dimensions one through
three and confirm that its worst transient equals the binary index.
The all-dimensional theorems follow from the proofs, not this enumeration.

Run from this directory:

```sh
python -m unittest test_algebraic_settling test_monomial_readout_bounds test_stopped_root_tail
python algebraic_settling_audit.py > results/algebraic-settling-obstruction.json
```

The 21 related tests pass. The
[audit artifact](results/algebraic-settling-obstruction.json) checks all
nine source hashes in the prior stopped-clock artifact and records nine
source hashes for this result. It performs zero new Snaperz sweeps,
154 literal monomial control steps, and 133 literal quadratic control
steps. Its reused discovery, stopped-run, and erasure work are separate
ledger entries. Those old clocks are arithmetic inputs to the new
dimension bounds, not results of the new control computations.

This closes the proposed uniform algebraic power models for the absorbing
clock formulation. It does not close the finite-time oracle problem.
A new constructor must exploit a genuinely different interface or an
irreversible/conditional update, and must obtain its parameters without
first computing the clock. More fitted permanent timers or refinements
of these nilpotent indices are not the next constructive target.
