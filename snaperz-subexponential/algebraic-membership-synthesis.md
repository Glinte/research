# Algebraic synthesis of a countable canonical membership predicate

**Conditional counting theorem.** Suppose that, at width n, the canonical
indicator on Catalan Dyck words of length 2n has a real weighted-automaton
representation of dimension at most d:

    f(w)=alpha M_(w_1) ... M_(w_(2n)) beta.                 (1)

There is a deterministic algorithm, given only n and d, that computes
the canonical period and terminal-one count in

    exp(O(d^2 log(n+d+1))) poly(n)                        (2)

bit operations under that representation promise. The matrices and
boundary vectors are not inputs and may depend on n. Their entries
need not be rational or have an assumed bit bound. In particular, a
representation theorem d=o(sqrt(n/log n)) would give the requested
exp(o(n)) pulse counter, without a separate synthesis hypothesis.

**The representation bound is unproved.** The algorithm here is a
constructive reduction to existential real algebra, not an unconditional
subexponential Snaperz counter. The implementation supplies the exact
aggregation and polynomial-constraint compiler; it does not implement
a general real-algebraic decision procedure.

This concerns a static membership predicate, not a low-dimensional
autonomous representation of A or its powers. The preceding temporal
and spatial power-rank obstructions therefore do not apply to (1).
It also differs from the uniform spectral models: the matrices are
allowed to vary with n, and no matrix spectrum is required to be invariant.

## 1. Three equations certify a root-containing invariant set

Treat the 2d^2+2d entries of alpha, beta, M_0, and M_1 as real variables
theta. Let W_n be all Dyck words of length 2n, and let F be the existing
four-state binary sweep, so F(W(x))=W(A_n x). Define polynomials

    B(theta) = sum_(w in W_n) f(w)^2 (f(w)-1)^2,
    I(theta) = sum_(w in W_n) (f(w)-f(F(w)))^2,
    R(theta) = f(1^n 0^n)-1.                              (3)

Because every term in the first two sums is nonnegative at every real
parameter point,

    B=I=R=0                                              (4)

is equivalent to: f takes only values zero and one on W_n, is
sweep-invariant there, and accepts the root. Behavior on other binary
words is unrestricted. Thus its accepted Catalan set is a union of
whole physical cycles containing the canonical cycle.

This is an exact all-state certificate, not a sampled training loss.
The equations must hold exactly. A small positive loss is not a proof
of Booleanity, soundness, or invariance.

## 2. Compile all sums without enumerating Catalan states

For j=1,2,3,4, let P_j=sum_(w in W_n) f(w)^j. Use j tensor copies of
the weighted automaton and a Dyck-prefix dynamic program. At bit
position t, retain height h and j automaton states. Transitions on zero
or one update the height, reject a negative height, and retain only
heights that can return to zero in the remaining positions. The tensor
boundary vectors provide the initial and final weights.

This takes O(n^2 d^(2j)) ring operations in a dense implementation.
It is valid with signed weights; different paths are combined by exact
addition. In particular,

    B=P_4-2P_3+P_2.                                      (5)

For C=sum_w f(w) f(F(w)), retain an input-automaton state, an
output-automaton state, the Dyck height, and one of the four sweep
transducer states. Each input bit advances the first automaton once
and the second by the emitted word, of length zero, one, or two.
At the end feed the sweep's terminal output to the second automaton.
Precompute the few output-word matrices. This uses O(n^2 d^4+d^3)
ring operations. Omitting terminal emissions would give a different
polynomial and an invalid invariance test.

Since F permutes W_n, its second moments agree with the input's, giving

    I=2(P_2-C).                                          (6)

The same dynamic program computes the candidate cardinality

    S=P_1,

and its terminal-one count V by requiring the final two bits to be
`10`. For Catalan occupancy words, that suffix is equivalent to the
last physical coordinate being one. The root polynomial R is obtained
by multiplying its fixed word. All of (3), S, and V are therefore
constructed from n and d without a root-orbit traversal or a membership
oracle.

## 3. Minimum cardinality isolates the root cycle under the promise

For an integer m, decide the existential formula

    exists theta: B=0 and I=0 and R=0 and S<=m.           (7)

Feasible parameter points always exist: the constant-one function has
a one-dimensional representation, padded with zero states to dimension
d. At every feasible point S is an integer in [1,C_n]. Binary search
therefore finds its minimum s* in O(n) feasibility queries.

Every feasible accepted set contains the root cycle, so s*>=p_n. If
that cycle's indicator has a representation of dimension at most d,
it is itself feasible, so s*=p_n. Every minimizing accepted set is then
exactly the root cycle: it contains its p_n states and has no room for
another state.

With the additional equality S=s*, a second integer binary search on
V finds v_n. Under the same promise every feasible minimizer has that
same terminal count. The section-parity theorem gives

    epsilon_n=v_n mod 2,
    T_n=(1+epsilon_n)p_n-n+1       for n>=2.

Width one is handled directly. The argument does not reconstruct phases,
a midpoint, or a long trajectory.

Without the representation promise, s* is only the smallest invariant
superset size available in this model; terminal counts may differ across
minimizers. Calling those values the canonical counts would be invalid.
The optimizer is not an independent certificate that the promise holds.

## 4. Charge polynomial expansion and real-algebraic feasibility

There are q=2d^2+2d real variables. Each f(w) has total degree 2n+2,
so all constructed polynomials have degree at most 8n+8. Their integer
coefficients have O(n log(d+1)+n) bits: the expansions sum at most
C_n times d^O(n) unit-coefficient path products, with bounded integer
multipliers. An integer threshold m adds O(n) bits.

A degree-8n+8 polynomial in q variables has at most
binom(q+8n+8,q) monomials. Expanding the ring dynamic programs above
by ordinary coefficient arithmetic consequently costs
exp(O(d^2 log(n+d+1))) poly(n) bit operations, including intermediate
polynomials. Introducing a fresh existential variable for every circuit
gate and then charging only the original q variables would be wrong;
the stated bound uses expanded polynomials.

Existential feasibility for a constant number of degree-O(n) integer
polynomials in q variables has singly exponential dependence on q and
polynomial dependence on coefficient bit size. This is the one-block,
no-free-variable specialization of the real quantifier-elimination
bound in [Basu's survey, Theorem 2.16](https://www.math.purdue.edu/~sbasu/raag_survey2011.pdf).
It yields (2) after the O(n) integer-search queries. The algorithm reasons
over real parameters directly; it need not guess a denominator bound
for a rational candidate or extract and round a numerical solution.

## 5. Parameter sharing gives a broader sufficient target

More generally, suppose a uniformly supplied sparse or dense automaton
family has dimension poly(n), but its entries and boundary vectors are
polynomials in only q parameters. Assume entry degrees and coefficient
bit sizes, and the family's construction cost, are polynomial in n.
The same compiler produces degree-poly(n) constraints with polynomial
coefficient bit sizes and n^O(q) monomials. Its synthesis-and-counting
cost is exp(O((q+1) log n)). Thus q=o(n/log n) suffices if the family
contains the canonical indicator at every width.

This charges the supplied architecture and its polynomial coefficients.
It does not permit hiding a period, a full orbit, or an exponential table
inside an uncharged constant. An arbitrary learned circuit does not
inherit the result: its four moments and sweep correlation must have
the specified polynomial-size aggregation programs.

For one unrestricted automaton state, f is constant on W_n because
every word has n zeros and n ones. Root acceptance therefore forces
the entire Catalan set. Increasing matrix dimension or using a richer
shared-parameter architecture is necessary once the root cycle is a
proper subset. This is a useful exact control for the synthesis setup.

## Verification and next research obligation

The implementation will compare symbolic moments, the sweep correlation,
and terminal counts with independent enumeration on small domains,
including signed rational automata. A known-color parameter family will
test exact all-state synthesis equations on a large domain without an
orbit traversal. A canonical-trie control will be labeled with its paid
orbit-construction cost rather than presented as a fast constructor.

The new obligation is a representation bound or a tractable shared-
parameter architecture containing the canonical indicator. Once such a
bound is proved, the constructor and integer count readout are supplied
by this theorem. Finite fitting alone does not establish that bound.
