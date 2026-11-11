# One static potential suffices for certified counting

**Theorem.** A single real-valued function h on C_n supplies a complete
canonical counting certificate. No separate indicator, Booleanity test,
or supplied period is necessary. Put r(x)=[x=R_n], Delta h=h A-h, and

    P=1+h(R_n)-h(A R_n),
    g(x)=Delta h(x)+P r(x),
    E(h)=sum_(x in C_n) (g(Ax)-g(x))^2.                    (1)

Then E(h)=0 if and only if h is a canonical clock potential: it has
increment 1 except for increment 1-p_n out of the root on the canonical
cycle, and is constant on every other cycle. Whenever E(h)=0,

    g=1_[canonical cycle],
    P=p_n,
    v_n=sum_(x in C_n) x_last*(h(Ax)-h(x))+P*R_last.       (2)

The final term is zero for n>=2 and is P=1 for n=1. The usual terminal
parity formula then gives the complete pulse count, with the width-one
exception handled explicitly.

For a supplied d-state real weighted automaton for h, the certificate
and readouts compile using **only second moments**, in O(n^2 d^4)
arithmetic operations in a dense implementation. This improves the
previous [indicator/potential compiler](algebraic-membership-synthesis.md),
which separately enforced Booleanity with fourth tensor powers.

Moreover, for a supplied linear family h_theta, the loss E(theta) is a
positive semidefinite quadratic. Its global minimum can be computed by
exact rational linear algebra. A zero minimum gives the true counts; a
positive minimum proves that the entire supplied linear family fails.
Neither outcome needs sampled membership labels or an orbit traversal.

The remaining obstacle is still representation: no uniformly cheap
family containing a canonical clock potential at all widths is known.
This is a certified synthesis interface, not yet a subexponential bound
for Snaperz counting.

The [approximate-potential extension](approximate-potential-counting.md)
relaxes this target further: sufficiently small positive loss also
certifies the exact integer counts by rounding. Its rational verifier
and linear-family wrapper are implemented. The same extension supplies
an inverse-linear lower bound on the loss of augmented-pair potentials
at infinitely many widths, excluding them from the relaxed target too.

## 1. Why one invariance equation isolates the root cycle

By construction g(R_n)=1. Since every summand of E is a real square,
E=0 means g is invariant under A, so it is constant on each cycle.

On a cycle C not containing the root, the sum of Delta h telescopes
to zero and r vanishes. Thus |C| times the constant value of g is zero,
so g=0 on C. On the root cycle, g is identically one. Summing there
gives p_n=P, and rearranging its definition gives the claimed increments
of h. This also proves the converse.

Booleanity is therefore a conclusion, not an independent constraint.
The argument is over the reals (or rationals), not a finite field in
which a cycle length might vanish. An exactly zero error is required;
a small numerical value is not a certificate.

In operator notation the sole equation is

    (A-I)^2 h + P (A-I)r = 0,

with P normalized by the first root edge. It describes a function of a
static state. It does not assume an autonomous low-dimensional update
for a vector of learned features.

## 2. A loss using two correlations and four boundary values

Let

    H2=sum h(x)^2,
    C1=sum h(x)h(Ax),       C2=sum h(x)h(A^2 x),
    B=h(A^-1 R_n)-3h(R_n)+3h(A R_n)-h(A^2 R_n).

Since A permutes C_n,

    sum (h A^2-2h A+h)^2 = 6H2-8C1+2C2.

The cross term against r A-r equals B, and the squared norm of r A-r
is two when n>=2, zero when n=1. Consequently

    E = 6H2-8C1+2C2+2P B+2P^2       (n>=2).              (3)

At n=1 omit the last term; all the other differences cancel and P=1.
Only three local sweeps/inverse sweeps from the root are needed to form
the boundary states. These are not a period traversal.

H2 uses the two-copy weighted-automaton/Dyck transfer. C1 uses the
four-state sweep transducer, and C2 its **fixed two-layer cascade**, with
sixteen control states. The latter's emissions have length at most three
and its terminal outputs length at most two. Keeping those terminal
outputs is essential. Each correlation needs two automaton copies and
therefore O(n^2 d^4) ring operations; this does not compile an arbitrary
large power.

For the terminal count, let b(x)=x_last. A one-copy input-word sum gives
sum b(x)h(x), and a one-copy output-transducer sum gives sum b(x)h(Ax).
Restrict the INPUT Dyck word to end in `10` in both sums. Their difference,
plus P at width one, is the readout in (2). Restricting the output word
instead would compute a different observable.

## 3. General nonlinear parameter synthesis

For an unrestricted d-state weighted automaton, there are
q=2d^2+2d real parameters. Each h value has degree 2n+2. The loss (3)
has degree at most 4n+4, and P and v have degree at most 2n+2.
Coefficient bit sizes are O(n log(d+1)+n). Exact expanded polynomials
and the same existential-real feasibility bound used in the preceding
theorem give total bit cost

    exp(O(d^2 log(n+d+1))) poly(n).                        (4)

Every exact solution has the same integer P=p_n and v=v_n. After testing
feasibility, integer binary searches recover both values in O(n) further
queries; no indicator optimization or solution rounding is required.
Searching increasing d eventually succeeds, since the finite canonical
phase function has a weighted-trie representation. Its unknown minimum
dimension is now the only representation-size parameter in (4).

A bound d=o(sqrt(n/log n)) would therefore suffice. This remains a
conditional asymptotic route. The compiler below does not implement a
general existential-real solver.

## 4. Linear feature families admit a complete exact solver

Suppose the architecture supplies rational weighted automata for
phi_0,...,phi_q and defines

    h_theta=phi_0+sum_(j=1)^q theta_j phi_j.               (5)

Allow phi_0=0 and omit a redundant constant feature if desired. A direct
sum represents (5); its dimension and rational coefficient bit sizes
are charged. More economical shared-state architectures are allowed
whenever their output h_theta is affine in theta.

P is affine in theta, each residual g A-g is affine, and hence

    E(theta)=theta^T Q theta+2 b^T theta+c,

where Q is positive semidefinite and b lies in its range. The latter
follows by writing the finite residual vector as L theta+a:
Q=L^T L and b=L^T a. The compiler forms Q,b,c by aggregation without
constructing that exponentially tall matrix L.

Solve Q theta=-b by rational Gaussian elimination, assigning zero to
free variables. This system is consistent; the obtained rational point
is a global minimizer. Its exact loss is c+b^T theta. If zero, read P,v
and return the certified pulse count. If positive, it is a rigorous
minimum over all real parameters in (5), so no model in the span works.
There is no numerical tolerance, sampled loss, or local optimum involved.

The compilation and linear solve have polynomial bit complexity in n
and the supplied rational architecture size. Thus a uniformly constructed
subexponential-size rational feature family spanning a clock potential
would itself give a subexponential counter. A basis obtained from an
already enumerated orbit has to pay for that enumeration.

The earlier [augmented-pair obstruction](pair-charge-clock-obstruction.md)
already excludes additive unary/pair features at widths 16q,16q+1,16q+2,
even on the canonical cycle alone. Do not expect this new solver to
repair that representation failure. Richer ordered features and compact
nonlinear matrix architectures remain possible.

## 5. Simple controls and limitations

A one-state weighted automaton is constant on all width-n Dyck words,
because each has n zeros and n ones. For n>=2 its loss is therefore
identically two, for all values of its parameters. Width one is the
genuine exception and has loss zero.

For h=theta*[x=R_n], the loss at n=2 is 2(theta-1)^2, so exact linear
synthesis recovers p_2=2 without a supplied period. At n>=3 the root
period is greater than two, and the root, its predecessor, and its second
predecessor are distinct. Direct substitution gives

    E=theta^2+(1-theta)^2+1,

whose exact minimum is 3/2. Enlarging a dictionary only with individually
enumerated root phases cannot provide a general shortcut: a clock
potential has p_n distinct values on the canonical cycle, so at most
one is zero. A potential supported on K individually listed states
therefore requires K>=p_n-1.

## 6. Exact synthesis and verification results

[potential_counter.py](potential_counter.py) implements the single-loss
compiler, fixed two-layer correlation, and `solve_linear_family`. The
solver expands the quadratic loss, solves its rational normal equations,
and independently recompiles the resulting rational model. Only an
exactly zero loss produces a `canonical_counts` result. A positive minimum
is reported as `infeasible_in_family`; a nonquadratic model is rejected
by this linear solver, while its general polynomial can still be compiled.

The [saved audit](results/potential-only-counting.json) compares 45 signed
rational cases and three symbolic cases with independent physical sweeps,
covering 597 enumerated comparison states. The unrestricted two-state
potential has 503 loss monomials at width two and 4286 at width three;
all coefficients agree with the independent enumerator. This contrasts
with 18148 monomials for the older width-two Booleanity polynomial, which
is no longer needed. The comparison is between explicit compiled
polynomials, not a lower bound on minimal circuit size.

The new solver constructs two parameterized coordinate families directly
from n, without a supplied orbit or period:

* Every sum of unary occupancy-value tables. It synthesizes exact counts
  at widths 1--3. At width four its global minimum loss is
  34470/45373; at width five it is 3518256039031/3002686839322. Thus no
  real coefficients in those complete unary families work at those widths.
* Every sum of pair occupancy-value tables. It synthesizes exact counts
  at widths 3--5, including the proper six-state canonical component
  inside the fourteen-state width-four domain. These are finite recovery
  controls; the earlier pair obstruction rules out this family as an
  all-width solution.

At width five the pair architecture has 176 automaton states and 155
parameters. Synthesis uses 21489 weighted path updates and 487500
Gaussian-elimination entry updates; rational re-verification uses another
19523 weighted path updates. Its normal-equation rank is 36, and the
selected coefficients have at most eight numerator/denominator bits.
It returns p=13, v=6, and pulses=9. The separately charged reference
lap runs only after synthesis and supplies none of its constraints.

The twelve synthesis controls include a constant gauge, singular feature
directions, and exact positive-minimum examples. Additional tests cover
affine offsets and rejection of a genuinely nonlinear parameterization.
Paid phase tries at widths 1,4,8,12 test the general certificate, with
their full orbit construction costs retained. The auditor distinguishes
those controls from the coordinate-family synthesis above.

```sh
python potential_counter_audit.py results/potential-only-counting.json
python -m unittest test_potential_counter test_algebraic_membership test_binary_power_rank
```

Eighteen focused tests pass. Finding a uniformly cheap richer feature
family, or proving a size bound for a nonlinear potential architecture,
remains the next substantive task. Increasing a pair table or a paid
phase trie is not such a construction.
