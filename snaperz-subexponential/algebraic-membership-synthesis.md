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

An optional second automaton for a clock potential also makes root
isolation independently checkable. Its equations certify the actual
canonical counts whenever they have an exact solution, even without an
assumed representation bound. Small indicator AND potential models would
then give a subexponential synthesis guarantee; neither size bound is
currently proved.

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

## 6. A potential makes root isolation independently certifiable

The minimum-size construction above needs a representation promise to
interpret its output as canonical. There is also a stronger certificate
whose correctness can be checked without that promise. Supply a second
weighted automaton h, of dimension e, and add the polynomial equation

    J = sum_(x in C_n)
          (h(Ax)-h(x)-f(x)+S*1_[x=R_n])^2 = 0,           (8)

where S=sum_x f(x) is the already compiled cardinality polynomial.
Keep all three equations (4).

**Root-isolation certificate theorem.** Equations (4) and (8) hold if
and only if f is the canonical indicator and h has the required clock
increments there, while being constant on every other physical cycle.
For the forward implication, f is constant, Boolean, and one on the
root cycle. Summing the increment equation around that cycle gives
0=p_n-S. On any other cycle of length ell, summation gives 0=ell*f,
so f is zero there. The reverse implication follows by assigning h
successive phase values on the root cycle and constants on the others.
This existence argument places no small-dimension bound on h.

Equation (8) alone is insufficient: f=1_[root], S=1, and h=0 satisfy
it at every width, but f fails sweep invariance on a nontrivial root
cycle. Invariance and root acceptance are essential. Booleanity, however,
becomes redundant once the clock equation is imposed: summing that
equation around every nonroot cycle forces its constant f value to zero,
and root acceptance fixes f=1 on the root cycle. The earlier claim that
all four equations were necessary was too strong.

The subsequent [potential-only theorem](potential-only-counting.md)
eliminates f entirely. Set P=1+h(root)-h(A root) and
g=h A-h+P*1_[root], then require only sum(g A-g)^2=0. It compiles with
second moments and a fixed two-sweep correlation. For a supplied linear
feature family, this loss is quadratic and an implemented exact rational
solver finds a certificate or proves infeasibility in the whole family.
The all-width representation problem remains open.

The new polynomial also compiles without orbit traversal. Set

    H2=sum h(x)^2,      HH=sum h(x)h(Ax),
    FH=sum f(x)h(x),   FH'=sum f(x)h(Ax).

The tensor-product and transducer programs already used above give all
four mixed moments, even when the two automata have different dimensions.
Expansion yields

    J = 2(H2-HH)+P2-2FH'+2FH
          +2S*(h(A R_n)-h(R_n)-f(R_n))+S^2.              (9)

Only the known first root image is needed in the boundary term. The
degree remains O(n), and the number of free real parameters is
2d^2+2d+2e^2+2e. Thus feasibility and exact count extraction cost
exp(O((d^2+e^2) log(n+d+e+1))) poly(n). Infeasibility at supplied
dimensions excludes that certificate size, rather than producing a
noncanonical superset count. If feasible, **every** solution has
S=p_n and the correct terminal count, so integer binary-search readout
is unambiguous. No minimum-cardinality hypothesis is needed in this
version.

Every finite instance has such automata at a sufficiently large dimension,
for example from a fully enumerated orbit and its phase values. A
subexponential guarantee still requires d,e=o(sqrt(n/log n)), or the
corresponding small shared-parameter bound. Static weighted-automaton
clock potentials are not the common autonomous A/EP quotients excluded
by the earlier potential-factor theorem; no state update on their
internal automaton coordinates is assumed.

In particular, let D_n be the least common dimension bound for an
indicator/potential pair, allowing zero padding. Trying d=e=1,2,... until
feasibility succeeds is an unconditional exact algorithm, with bit cost
exp(O(D_n^2 log(n+D_n+1))) poly(n). Each successful solve certifies the
count, and some finite D_n always exists. This is a parameterized bound,
not a subexponential bound in n: the necessary growth estimate for D_n
is precisely what remains unknown. The implementation here compiles
these feasibility problems but does not run that general solver loop.

## 7. Verification and next research obligation

[algebraic_membership.py](algebraic_membership.py) implements the exact
moment, correlation, and polynomial compilers. `compile_certificate`
produces (3), S, and V; `compile_root_isolation` adds (8). With supplied
exact rational models, the latter reports canonical counts only when
all four equations vanish. With polynomial parameters it returns
equations for solving, not a numerical certificate.

The [audit](results/algebraic-membership-synthesis.json) compares 36
signed rational cases and four symbolic cases with literal physical
sweeps over small Catalan domains. This includes a fully unrestricted
two-state, twelve-parameter model at width two: its Booleanity polynomial
has 18148 monomials, checked coefficient by coefficient against the
independent enumerator. Larger polynomial records retain coefficient
digests and counts; the compiler reproduces all coefficients.

A 42-state, one-parameter architecture represents f=1-theta*chi, using
the known three-cell color. At widths 4,12,50,100 the compiler finds

    B=c theta^2(theta-1)^2,   c>0,   I=R=0.

These equations have exactly theta=0,1 as their real solutions, and
S is strictly decreasing, so theta=1 is the exact minimum in this
family. At width fifty it counts 903535939906125234488584272 states and
232934219513742506137280370 terminal-one states in 52285 weighted path
updates. At width one hundred it takes 195085 updates. Neither control
enumerates states or a physical orbit. They recover an old invariant,
not the canonical set. Polynomial coefficient arithmetic is additional
to the reported path-update counts.

Fifteen separate root-isolation equation controls agree with direct
squared-error sums. Fully enumerated canonical tries at widths 4,5,8
and their phase potentials pass all four equations and recover the
complete pulse counts. Their 6,13,30 construction sweeps are charged;
these are validation controls, not fast model constructors. The
width-four union of the canonical six-cycle with a foreign three-cycle
passes (4) but has isolation error 12 for the canonical clock potential.
No potential can make it pass (8), by the cycle-sum proof. Tests also
check clock shifts, corrupted phase values, the width-one exception,
terminal emissions, and honest budget exhaustion.

```sh
python algebraic_membership_audit.py results/algebraic-membership-synthesis.json
python -m unittest test_algebraic_membership test_binary_power_rank test_countable_membership
```

The new obligation is a representation bound or a tractable shared-
parameter architecture containing the canonical indicator, optionally
with a clock potential for independently certified root isolation. Once
such a bound is proved, the constructor and integer count readout are
supplied by the theorem. The aggregate equations also provide an exact
loss for model discovery without enumerated positive labels. Finite
fitting or small floating-point loss alone does not establish the bound
or certify a count.
