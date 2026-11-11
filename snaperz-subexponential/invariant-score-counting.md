# Exact invariant scores permit quadratic synthesis and squared readouts

The approximate score-and-clock route has a useful complementary case:
retain exact score invariance and root normalization, while allowing
non-Boolean scores and a positive clock residual. Then **second moments
and flooring give exact counts**, and synthesis in any supplied rational
linear feature families is entirely quadratic. No general real-feasibility
solver or small number of score parameters is required in this interface.

This is a conditional constructive route. A uniformly cheap feature family
passing the certificate at every width is still unknown.

## 1. A one-sided count certificate

Let A permute a finite domain, let R be its distinguished root, and let
f be the indicator of the root cycle. Suppose real functions s,h satisfy

    s(Ax)=s(x) for every x,       s(R)=1.

Write

    J=sum_(x!=R) (h(Ax)-h(x)-s(x))^2.

Then

    0 <= sum_x s(x)^2 - sum_x f(x) <= J.                (1)

For every observable w taking values zero or one, also

    0 <= sum_x w(x)s(x)^2 - sum_x w(x)f(x) <= J.        (2)

**Proof.** On the canonical cycle, s=1. On a foreign cycle C of length
ell, s has a constant value a_C. The h differences telescope, so its
residuals have sum -ell*a_C. Cauchy--Schwarz gives

    J_C >= ell*a_C^2.

Summing over all foreign cycles bounds their total squared score by J.
The canonical cycle has no score error, and its contribution to J is
nonnegative. Equations (1)-(2) follow, including their lower bounds.

Consequently **J<1 suffices** for

    p_n = floor(sum_(x in C_n) s(x)^2),
    v_n = floor(sum_(x in C_n) x_last*s(x)^2).           (3)

Terminal parity gives the physical pulse count as before. The theorem
allows signed scores, foreign fixed points, and positive clock error.
It applies at n=1 as well. Flooring is justified by the one-sided
overestimate, not by nearest-integer rounding. At J=1, this certificate
is inconclusive; a foreign fixed point with score one gives a counterexample.

Membership itself is also exact: s(x)=1 holds precisely on the canonical
cycle, since a foreign value with magnitude at least one would force
J>=1. On Snaperz, foreign cycles have length at least two, so their score
magnitude is less than 1/sqrt(2). Neither membership testing nor (3)
requires a Boolean score or a fourth moment.

## 2. Only second moments are needed

Compile

    I=sum (sA-s)^2,      r=s(R),
    Q=sum s^2,          V=sum x_last*s^2,
    J=sum_(x!=R) (hA-h-s)^2.

The mixed moment and sweep-correlation identity from the
[robust compiler](robust-root-isolation.md#5-the-losses-compile-without-discovering-an-orbit)
evaluates J, including removal of the root residual. The score moments
needed here have degree only two. A dense arithmetic bound for d-state
and e-state weighted automata is O(n^2(d^4+e^4+d^2 e^2)), with polynomial
rational coefficient-bit cost in n and the supplied encoding.

The exact sufficient conditions are I=0, r=1, J<1. A failed sufficient
condition does not prove that the threshold score is noncanonical or
that every other counting certificate fails.

## 3. Joint score and clock synthesis is rational linear algebra

Take supplied rational affine feature families

    s_theta=phi_0+sum_i theta_i phi_i,
    h_eta=psi_0+sum_j eta_j psi_j.

Both

    F(theta,eta)=I(theta)+(r(theta)-1)^2

and J(theta,eta) are positive semidefinite quadratic polynomials. Every
coefficient is obtained by the second-moment compiler, without a list of
the domain states or a canonical orbit.

First minimize F by rational normal equations. If its minimum is
positive, the entire family fails exact invariance and normalization.
If its minimum is zero, its complete zero set is an affine space

    z=z_0+N u,       z=(theta,eta),                     (4)

where N spans the kernel of F's Gram matrix. Minimize the quadratic
J(z_0+N u) by another rational normal-equation solve. Its exact minimum
is attained. If it is below one, reconstruct the two rational models,
independently recompile all losses, and use (3). Otherwise no pair in
the supplied families satisfies this certificate.

Let S include all feature automata, affine offsets, and rational
encodings. Direct sums, polynomial coefficient expansion, both rational
eliminations, and re-verification have total bit cost poly(n,S). Therefore
a uniformly constructed exp(o(n))-size family containing a feasible
pair suffices for a fully constructive subexponential counter. There is
no separate q=o(n) score-parameter requirement and no unimplemented
nonlinear feasibility step in this route. The missing obligation is the
uniform feasible-family construction.

The [uniform invertible-score obstruction](uniform-invertible-score-obstruction.md)
now rules out nontrivial conserved scores built from fixed invertible
letter matrices and fixed polynomial readouts across all large widths.
This is a restriction on uniform feature architecture, not on the solver
above: singular feature automata and arbitrarily width-dependent fitted
coefficients are allowed here. The uniform sector control below has
singular transitions. No claim is made that singularity alone produces
useful canonical features.

The [uniform DFA compiler](uniform-dfa-invariants.md) now constructs the
complete normalized invariant score family for fixed deterministic
transition tables, including singular ones. Final-state coefficients
are constant on exactly computed components; root components are fixed
to one and every other component has a free parameter. A finite Dyck
grammar also handles eventual invariance, with an exact common width
cutoff valid for the whole affine family. No canonical labels enter.
This supplies an input family to the solver above, not a guarantee that
its clock residual passes. Requiring one invariant architecture across
widths is stronger than solving at a single width with arbitrary features.

For finite reversible features, the
[fixed-width theorem](fixed-width-reversible-obstruction.md) also covers
arbitrary width-dependent fitted coefficients or decoders. At a single
sufficiently large width, exact invariance already forces a constant
score. Singular features and larger growing architectures remain
available to the solver; arbitrary coefficient fitting alone does not
repair a bounded reversible architecture.

The [balanced-block collision theorem](balanced-block-filter-obstruction.md)
also excludes scores read from q=o(sqrt(n))-state reversible deterministic
automata, even with arbitrary width-dependent readouts and a separate
root marker. Its singular-model extension proves that any score depending
only on the sector bit, root marker, and n fails this certificate at every
even n>=6, for **every** clock. The positive width-four control remains
valid; additional score features remain outside that restriction.

The [commutative-counter collision theorem](sector-counter-collisions.md)
also excludes scores given by **any** readout of the complete transition
histogram of the sector DFA, with arbitrary counter weights, moduli,
and a separate root marker. At every even n>=8, the canonical phase
A^2 O_n shares those features with exponentially many states of color
chi=1. An invariant normalized score therefore equals one on a foreign
cycle, forcing J>=1 for every clock. The same collision excludes the
fully approximate robust certificate via its exact threshold-membership
conclusion. It does not exclude an extra chi feature, which distinguishes
these witnesses, or arbitrary refinements of the base automaton.

The [joint-promise extension](joint-counter-collisions.md) preserves the
counter collision inside c=chi=eta=0 and S_0, also matching aligned-pair
histograms within pair-position parity classes. The later
[section-prefix theorem](section-prefix-recognizer.md) proves that its
first-bit-one words miss I_16 and are foreign at every even n>=18.
This excludes the present certificate for every score read from the
original feature packet, with any clock, throughout those widths. The
extra I_16 flag distinguishes that foreign half. Within I_16 the known
bound concerns exponentially many survivors and does not itself give
an all-width score exclusion. The nonzero word 01 is canonical at width
32, so retained nonzero words cannot simply be used as foreign witnesses.

The [erodible-domain version](erodible-block-filter-obstruction.md) shows
that adding erasure-core and known-color flags does not rescue a score
read from a q=o(sqrt(n))-state reversible automaton at even widths.
The constructed foreign states and O_n agree on all those features.
The sector flag distinguishes this family, so an erodible-sector
restriction or additional singular features are not excluded by it.

This does not supersede the fully approximate certificate: exact
invariance can be a stronger representation demand. The two routes have
different assumptions and should be compared on actual feature families.

## 4. Local additive score features still cannot work uniformly

The [erodible cube obstruction](local-score-obstruction.md) gives a
stronger lower bound here because invariance and normalization force
the score to equal one at the unique canonical cube vertex.

At width n=2m>=6, put r=m-2 and

    L(r,k)=sum_(j=0)^min(k,r) binom(r,j).

A score formed from arbitrary sums of functions of at most k augmented
cells restricts to a degree-k polynomial on the cube. Its Fourier
coefficients obey sum_T hat_s(T)=s(0)=1 and have at most L(r,k) allowed
positions. Cauchy--Schwarz and orthogonality give

    sum_b s(b)^2 >= 2^r/L(r,k).

Only b=0 is canonical, so the clock inequality in section 1 implies

    J >= 2^r/L(r,k)-1.                                 (5)

Thus J<1 requires L(r,k)>2^(r-1), hence k>=ceil(r/2).
For k=o(n), (5) is 2^(n/2-o(n)), independent of the number of score
features, their coefficients, or the clock architecture. The witness
states are all erodible with the known prefix colors zero. This excludes
the entire sublinear-interaction score class from this new quadratic
certificate, without assuming exponential growth of p_n.

Global automaton features, products of local tests, and arbitrary
nonlinear decoders are outside this exclusion. The small global sector
feature is an explicit example escaping the cube restriction; it still
accepts foreign cycles in general.

## 5. Implementation and controls

[invariant_score_counter.py](invariant_score_counter.py) implements the
second-moment verifier and both rational minimizations, including the
full affine minimizer space of a singular feasibility Gram matrix.
Successful synthesis reconstructs both models and independently compiles
their rational losses and readouts. A positive feasibility minimum or
minimum clock residual at least one excludes the complete supplied
family for this certificate. Resource caps give no such conclusion.

A useful positive control uses the uniform sector indicator g, without
an orbit-derived feature. At width four, take the score family

    s=theta*g+beta*1_[root]+1/5

and the complete unary occupancy clock family. The joint solver obtains
theta=4/5, beta=0 and the exact clock minimum J=386/425<1. Its readouts are

    Q=158/25,       V=29/25,

so the exact outputs are p_4=6, v_4=1, and T_4=9. The same score has
Booleanity loss 128/625, failing the fully approximate certificate.
Its raw sum 38/5 and cubic sum 854/125 both round to incorrect periods.
This is a positive non-Boolean synthesis control with zero source-orbit
sweeps. At width six the corresponding zero-offset sector/unary family
is excluded; this is not an all-width feature construction.

A separate paid control gives Q=62/9 with p=6 and J=8/9. Nearest-integer
rounding gives seven, demonstrating why the one-sided theorem uses
flooring. This second control explicitly pays for the canonical source
orbit and supplies no model-size evidence.

The [saved audit](results/invariant-score-counting.json) includes fifteen
signed rational and three symbolic compiler comparisons against 201
literal Catalan comparison states. Two hundred independent permutation
cases cover 3,638 states, including 69 cases with foreign fixed points;
105 cases meet the certificate. Forty-four normalized cube projections
attain the restricted error used in (5). Large-width clock lower bounds
are computed with exact binomial sums and no orbit enumeration.

```sh
python invariant_score_audit.py results/invariant-score-counting.json
python -m unittest test_invariant_score_counter test_local_score_obstruction test_robust_root_isolation test_amplified_potential test_approximate_potential test_potential_counter test_algebraic_membership test_binary_power_rank
```

All 60 focused tests pass, including non-Boolean synthesis, signed scores,
strict budget boundaries, affine offsets, singular constraints, empty
parameter blocks, complete family exclusions, and inconclusive caps.
