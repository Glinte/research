# Sparse rational trajectory formulas cannot skip a long bounded-mass orbit

This continuation addresses a class that the fixed-branch grammar theorem
does not cover: formulas for the actual coordinates that may change gate
branches internally. It also removes the explicit-motif-discovery assumption
from the earlier flat affine-loop obstruction.

**Result.** An explicit collection of sparse rational coordinate formulas
covering N distinct states of mass M requires at least N/(M+1) formula
units, in the precise positive-parameter model below. Large binary-encoded
exponents do not evade the bound. For the canonical physical orbit this is
an unconditional lower bound p_L/(L+1) on that representation.

This is not a lower bound for every counting algorithm. In particular,
we have not proved exponential growth of p_L. The conclusion is that
this class cannot turn an orbit that is not subexponential into a
subexponential-size trajectory representation. It does not exclude a
formula for p_L itself, modular arithmetic, arbitrary arithmetic circuits,
or deep parameterized nesting.

## 1. Representation and cost

A chart consists of a vector of functions

    x_i(t) = P_i(t)/Q_i(t),

and a set of distinct positive real parameter values. At those parameters
every denominator is nonzero, and the resulting vectors are distinct
nonnegative integer states of total mass M. The parameter set need not
be consecutive or cheaply described. Its description is granted for free;
this makes the lower bound stronger. There is no assumed common branch
itinerary, or even any required dynamics between these states.

Each P_i and Q_i is an explicitly listed sparse polynomial. Arbitrarily
large integer exponents and real coefficients are allowed. The same proof
also allows real exponents on the positive parameter domain. Coefficient
and exponent bit costs can only increase the representation cost.

For a nonconstant coordinate function, let k_i be the cardinality of the
union of the exponent supports of P_i and Q_i after combining equal terms.
It is at least two. Charge that chart

    c = min_(nonconstant coordinates i) (k_i-1).

An all-constant chart is charged one unit. These charges are bounded by
the actual number of explicitly stored terms (plus a chart header).
They deliberately undercharge the other coordinates and all parameters.
Let C be the sum of the chart charges. Overlap between charts is allowed.

Templates instantiated with different coefficients or additional free
parameters are different charts here. A program generating exponentially
many such instances is not charged merely once; it lies outside this
explicit-chart representation. Likewise, a factored or circuit description
is not charged as its fully expanded sparse polynomial unless expansion
is actually part of the representation.

## 2. The root-count lemma

A nonzero sum of k distinct real powers of t has at most k-1 distinct
positive zeros. Here is a proof requiring no root-isolation algorithm.
Divide by its smallest power of t, which preserves positive zeros. If
k>1, the derivative has exactly k-1 nonzero terms. By induction it has
at most k-2 positive zeros. Rolle's theorem then bounds the original
function's positive zeros by k-1. The one-term case has no positive zero.

For integer exponents this is also a consequence of
[Descartes' rule of signs, DLMF 1.11(ii)](https://dlmf.nist.gov/1.11#ii).
The elementary proof above is the only fact needed here.

**Lemma.** If f=P/Q is nonconstant and the union of its numerator and
denominator supports has size k, then f takes values in {0,...,M} at
at most (M+1)(k-1) distinct positive parameters where Q is nonzero.

**Proof.** For each integer v in {0,...,M}, P-vQ is nonzero as a function,
because otherwise f would be the constant v. It has at most k terms,
hence at most k-1 positive zeros. Every admissible parameter is one of
these zeros for its particular value v. Sum over the M+1 possible values.
Common factors, cancellations, poles between sampled points, and rational
coefficients do not invalidate this argument.

## 3. The trajectory-cover theorem

**Theorem.** If the charts above cover N distinct mass-M states, then

    N <= (M+1) C.

**Proof.** An all-constant vector chart covers at most one distinct state.
Otherwise choose a nonconstant coordinate attaining its charge c. Every
covered state has that coordinate in {0,...,M}. The lemma bounds the
chart's admissible parameters, and hence its covered states, by (M+1)c.
Sum over charts. Counting overlaps only increases this upper bound.

The theorem holds even when a chart is only asserted to be correct on
a disconnected, adversarially chosen subset of its parameter values.
No continuity of the *discrete state sequence* is assumed. The use of
Rolle's theorem concerns the displayed real functions only.

### Index conventions, residues, and other bases

- A chart may additionally include t=0 when its formulas are defined
  there, at a cost of one exceptional point: its capacity becomes
  1+(M+1)c. Alternatively charge that point as a singleton chart.
- With integer exponents and arbitrary real parameters, split into
  positive and negative t, replacing t by -t on the latter. There is
  at most one zero parameter. The capacity is at most 1+2(M+1)c.
  Thus sparse formulas in an affine-shifted iteration parameter are
  covered too, without expanding a large shifted power.
- An explicitly listed piecewise or residue-class formula is a list
  of charts. The theorem sums their costs even if each chart's domain
  is selected for free. A residue selector alone does not get charged
  as all of its branches when those branches are not explicitly listed;
  such a succinct program is outside this model.
- The same positive-parameter bound holds for ratios of sparse sums
  of real exponentials exp(lambda*t): set u=exp(t), obtaining sums of
  real powers of positive u. This excludes oscillatory complex bases.

## 4. Consequences for Snaperz counting

The p_L states A_L^t R_L, 0<=t<p_L, are distinct and have mass L.
Therefore any explicit chart cover of this full lap has

    C >= p_L/(L+1).

Since L+1=exp(o(L)), a subexponential-size cover of this kind is possible
only if p_L itself is subexponential, in which case direct simulation
already supplies a subexponential pulse counter. This conclusion does
not assume or prove that canonical periods actually grow exponentially.
It also does not depend on how the charts were discovered or certified.

For the certified 16-coordinate return map F_(31,435), let n=L-16 and
N be its primitive root period. Its step weight a+466 is at most n+466.
The return states have mass n. Thus

    p_L <= (n+466) N <= (n+466)(n+1) C.

So explicitly listing sparse rational charts of *section endpoints*
still cannot save more than a polynomial factor in representation size.
This covers candidate formulas for repeated padding corrections when
those formulas reconstruct every F endpoint. It does not cover an
arithmetic first-return summary that skips an unbounded number of such
endpoints without representing them.

### Bounded nesting requires growing depth

Consider a tree-shaped loop program with S primitive-step leaves and
nesting depth h. Each repeat body has a positive integral repeat count;
concatenation is explicit, and repeated bodies are stored once as loop
children. Suppose the R starting states of each executed repeat have a
chart with at most s support-union terms in a nonconstant coordinate,
or are an all-constant vector. All these starts lie before the first
root return, so they are distinct. Parameters may depend on outer loop
indices, but s is a uniform bound over those instantiations.

For positive local indices, each repeat count is at most

    B = max(1,(M+1)(s-1)).

For an affine-shifted real index, use B=1+2(M+1)max(1,s-1).
Each tree leaf expands at most B^h times, hence the total number N of
primitive steps satisfies

    N <= S B^h.

If M, S and s are polynomial in L while N>=exp(cL), this requires
h=Omega(L/log L). It rules out bounded-depth polynomial-size loop trees
under these endpoint-formula assumptions. It does **not** rule out
arbitrary depth, concatenation DAGs with uncharged reuse, or nested
programs whose endpoint functions are outside the stated sparse class.

## 5. Scope and the next surviving mechanisms

The closest prior result is the flat affine-ray bound in
[near-canonical-mass.md](near-canonical-mass.md). That argument charges
explicit discovery of each motif and assumes affine displacement. The
new argument permits rational functions, arbitrarily high sparse powers,
nonconsecutive domains, and changing reset branches; it bounds the final
representation even if supplied for free. The proof is a direct use of
a classical root bound, not a claim of a new general fewnomial theorem.

The [fixed-guard grammar obstruction](arithmetic-grammar-obstruction.md)
instead constrains ordered branch labels and arbitrary grammar sharing.
Neither theorem subsumes the other: this one allows branch changes but
charges explicit chart instances and does not control general DAG reuse.

Possible escapes include floor/mod operations, succinct branch-generating
programs, sufficiently deep parameterized recursion, aggregate formulas
that never reconstruct all endpoints, or a proof that p_L=exp(o(L)).
These are boundaries of this theorem, not constructed counting algorithms.
The original counting goal remains active.
