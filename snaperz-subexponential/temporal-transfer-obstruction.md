# Exact root-return transfers require orbit-scale temporal dimension

The modular/reset continuation revisited the compact candidate-history
matrix in [root-flux-relations.md](root-flux-relations.md). That matrix
omits suffix constraints. Could a modest enlargement enforce the full
physical history, perhaps using nondeterministic paths or signed weights
to cancel spurious candidates?

**No, within a uniform finite linear transfer in elapsed time.** A
one-sweep transfer whose first positive accepted time is the canonical
period p_L requires dimension at least p_L over every field. If edges
carry polynomial duration labels of degree at most W, dimension d must
satisfy dW>=p_L. The conclusion already follows from correctness through
the first return; exact later counts are unnecessary.

This is a broad aggregate-representation obstruction, not a proof that
all Snaperz counting is hard. It is conditional on neither exponential
period growth nor any branch-word description. Its asymptotic implication
is that these explicit transfers cannot improve the exponential versus
subexponential classification of direct simulation when W is polynomial
in L. We still do not know that canonical periods are exponential.

The separate [binary-time obstruction](binary-time-obstruction.md) treats
machines that read the digits of t rather than applying one fixed matrix
t times. It forces width at least the part of p coprime to the input base,
even for position-dependent transitions at a fixed digit length. That
theorem needs a multiple-lap query horizon. The theorem here needs
correctness only through the first return, but its full p bound must
not be transferred unchanged to digit models.

## 1. First-return delay forces full Hankel rank

Work over any field K. Fix a length L and a time-independent d-by-d
matrix M, row vector alpha and column vector beta, and set

    a_t = alpha M^t beta,   t>=0.

Assume only that for some p>=1,

    a_1 = ... = a_(p-1) = 0,   a_p != 0.

No condition is imposed on a_0 or on times after p. Form the p-by-p
matrix H_(i,j)=a_(i+j+1), with 0<=i,j<p. Factor it as

    H_(i,j) = (alpha M^i) (M^(j+1) beta).

Thus rank H<=d. On the other hand, entries with i+j+1<p are zero,
and those on the antidiagonal i+j+1=p are a_p. Reversing the columns
makes H triangular with nonzero diagonal a_p. Hence

    det H = (-1)^(p(p-1)/2) a_p^p != 0,
    rank H = p,   d>=p.

This proof works unchanged when the characteristic divides p. Reducing
coefficients modulo a prime does not remove the rank witness if the
first true return still has nonzero output.

If a_0=0 as well, the (p+1)-by-(p+1) unshifted matrix a_(i+j) is
antitriangular with diagonal a_p. It yields the stronger d>=p+1.
In particular, an exact primitive-first-return indicator requires p+1
states; an exact all-return indicator requires p states, attained by
the ordinary cyclic shift matrix of size p.

The factorization is the standard Hankel lower bound for weighted
automata; see [Kiefer, Notes on Equivalence and Minimization of Weighted
Automata (2020)](https://arxiv.org/abs/2009.01217). The proof above is
self-contained. The contribution here is its explicit application to
the proposed Snaperz temporal relation and its duration-weighted variants,
not a claim of a new automata-theoretic rank theorem.

## 2. What counts as an accepted return

For the canonical permutation, the exact return indicator is

    r_t = 1[A_L^t R_L=R_L] = 1[p_L divides t].

The first theorem applies to any linear transfer accepting exactly its
first positive return: all earlier coefficients must be zero, and the
coefficient at p_L must be nonzero. The values at accepted times need
not equal one. Paths may branch nondeterministically; weights may be
negative, complex, or finite-field elements; cancellation is allowed.
There need not be a decoder reconstructing physical states.

Consequently a small signed transfer cannot repair the missing suffix
constraints of the two-column candidate-history matrix while retaining
one fixed matrix for all queried elapsed times. This extends the earlier
deterministic unique-marker obstruction to linear aggregate models.
It also differs from the sparse-trajectory theorem, since no coordinate
formula or endpoint reconstruction is required.

## 3. Polynomial duration labels

Let M(z) be a d-by-d polynomial matrix, with entries of degree at most W,
and suppose I-M(0) is invertible. Constant alpha and beta give the formal
series

    F(z) = alpha (I-M(z))^(-1) beta = sum_(t>=0) a_t z^t.

In an ordinary duration-labelled path model, an edge with duration ell
and scalar weight c contributes c z^ell. Zero-duration edges are allowed
under the invertibility assumption. For positive durations the inverse
is the usual formal walk sum. Zero-duration feedback is interpreted by
its algebraic inverse, without claiming convergence of an infinite sum
of zero-duration walks. Positivity is not required.

By the adjugate formula, F=N/D with

    D(0)!=0,   deg D<=dW,   deg N<=(d-1)W.

If the first positive nonzero coefficient occurs at p, then
F(z)-a_0 has order exactly p at zero. Its numerator N-a_0D is a nonzero
polynomial of degree at most dW. Its order at zero cannot exceed its
degree. Therefore

    p <= dW.

If a_0=0, the same argument sharpens this to p<=(d-1)W. Polynomial
input/output vectors of degrees B_in and B_out give the general bound
p<=dW+B_in+B_out. An explicit direct-output polynomial must also have
its degree charged.

For the exact all-return series F=1/(1-z^p), denominator divisibility
gives another proof: its reduced denominator has degree p over every
field, even when 1-z^p has repeated factors.

### Rational edges and a row-degree budget

More generally clear denominators row by row, obtaining

    B(z) = diag(D_i(z)) (I-M(z)),

where D_i(0)!=0, B(0) is invertible, and the degree of every entry in
row i of B, as well as deg D_i, is at most b_i. For constant boundary
vectors,

    F = alpha B^(-1) diag(D_i) beta.

Both its adjugate numerator and determinant denominator have degree at
most sum_i b_i: a cofactor multiplying D_i omits row i, so its degree
is at most sum_(j!=i)b_j + b_i. The same order-of-vanishing proof yields

    p <= sum_i b_i.

This budget includes denominator-clearing growth. It cannot be replaced
by just the number of rational entries or sparse monomials.

## 4. Consequences and genuine escapes

- **Physical one-step transfer:** d>=p_L. An explicit matrix cannot be
  constructed in exp(o(L)) size when p_L is not exp(o(L)).
- **Polynomial-duration transfer:** if W=poly(L), then d>=p_L/poly(L).
  A bounded number of physical coordinates removed in a section does
  not change this exponential-versus-subexponential conclusion.
- **Section-step transfer:** for F_(31,435) at dimension n=L-16, let N
  be its root period in section steps. The same theorem gives d>=N.
  Because each section has physical duration at most n+466,
  d>=p_L/(n+466). No exact value of N is needed for this lower bound.
- **Support instead of exact counts:** the bound still applies when
  nonzero means acceptance, because the proof only needs zero outputs
  before the first hit and a nonzero output at that hit. It does not
  cover a final nonlinear sign, threshold, or equality test on an output
  that is nonzero at earlier nonreturns.

The following possibilities remain outside the theorem:

1. An exponentially large delay encoded in binary. One state with the
   single duration-labelled self-loop z^p gives F=1/(1-z^p). Its explicit
   degree budget is p although its encoding takes O(log p) bits. This is
   not an algorithm to discover p, but it shows why the theorem cannot
   charge only sparse support or matrix dimension.
2. A succinct or recursively specified transfer of large implicit
   dimension, with an independently proved cheap evaluation algorithm.
3. Matrices depending on the queried horizon, time-dependent transitions,
   nonlinear acceptance, floor/mod programs, or aggregate identities that
   produce the period directly instead of its temporal acceptance series.
4. Numerical approximation or a test that is correct only at a selected
   set of queried times. The theorem needs the full initial zero gap.

Neither writing z^p on an edge nor using a nonlinear test is itself a
solution: each still requires a canonical constructor and a bit-cost
bound. The sparse-formula and temporal-transfer obstructions leave
different gaps and must not be conflated.

## 5. Research decision

Stop attempting to complete the root-marked temporal relation as an
explicit small linear transfer with polynomially bounded durations,
including signed and finite-field refinements. Its small size currently
depends on admitting spurious histories, not just on an insufficient
choice of coefficients that can be repaired cheaply.

The next surviving modular direction must perform a nonlinear transaction
or construct long weighted returns without expanding them into bounded
duration states. No such canonical composition has been established in
this continuation. The active goal is not marked complete by this
representation bound.

## 6. Finite audits and reproducibility

The [audit](temporal_transfer_audit.py) uses exact integer arithmetic and
finite-field elimination, with [saved records](results/temporal-transfer-obstruction.json).
It checks:

- 128 prescribed first-return gaps with arbitrary later coefficients,
  over fields of characteristics 2, 3, 5, and 101. Both shifted and
  primitive-first-return Hankel ranks attain the proved lower bounds.
- Literal canonical trajectories at every width 1 through 14, including
  a second physical lap, followed by both rank checks over all four fields.
- 960 signed polynomial-duration transfer instances, over the integers
  and three finite fields. Every observed first positive coefficient obeys
  its dimension/degree bound. No-support records are bounded observations,
  not claims based on an unbounded search.
- The one-state delay-257 escape: its temporal Hankel rank is 257 despite
  having one graph vertex. This validates the need to charge duration.
- The partial two-column relation's spurious return at width 6 and time 8;
  the literal canonical period is 14.

Seven unit tests cover characteristic dividing the period, arbitrary
post-return coefficients, signed cancellation, sharp duration bounds,
large-delay escape, vanishing acceptance modulo a prime, and invalid
audit inputs. The all-field and all-width claims follow from the proofs,
not from these finite checks.

    python3 -m unittest -q test_temporal_transfer
    python3 temporal_transfer_audit.py > results/temporal-transfer-obstruction.json
