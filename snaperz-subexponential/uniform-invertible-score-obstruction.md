# Uniform invertible automata cannot supply nontrivial conserved scores

The [fixed-width follow-up](fixed-width-reversible-obstruction.md) removes
the fixed-readout restriction for finite groups: arbitrary decoders at
one sufficiently large width obey a quantitative oscillation bound.
It also proves exponential false-positive counts for sound Boolean
filters from bounded reversible architectures, without assuming filter
invariance. The polynomial-readout theorem over arbitrary fields below
retains its uniform-model scope.

**Theorem.** Fix a field K, matrices U,V in GL_d(K), and any polynomial
scalar function f of the matrix entries. None may depend on the width.
For a Catalan state x of width n, put

    P(x)=U^(x_0) V U^(x_1) V ... U^(x_(n-1)) V.

If f(P(A_n x))=f(P(x)) for every Catalan x at every sufficiently large
width n, then at every width

    f(P(x))=f((UV)^n).                                    (1)

There is **no conjugacy-invariance assumption on f**. In particular,
an ordinary weighted-automaton score alpha P(x) beta with two invertible
letter matrices cannot be a nonconstant uniform conserved quantity.
Every fixed dimension, every characteristic, and spectral-parameter
fields are allowed. A nonconstant example at even one width therefore
forces sweep-invariance failures at infinitely many widths.

For a finite group, the same conclusion holds for **any** readout into
any set, not just a polynomial, character, or class function.

There is also a quantitative version for finite groups with a fixed
real-valued readout: even a **subexponential total invariance loss** at
all large widths forces exact invariance, hence the same width-only
conclusion. Constant positive error budgets do not bypass this version.

This strengthens the [spectral obstruction](uniform-spectral-obstruction.md).
The new ingredient is an insertion identity inside a prefix of positive
Dyck height. It makes conjugacy invariance unnecessary.

The conclusion excludes a broad uniform score architecture, not general
counting. Singular letter matrices, position-dependent transitions,
genuinely width-dependent parameters, nonlinear readouts over infinite
groups, and invariance only on canonical cycles or other promised domains
(such as the erodible domain) are outside the theorem.
The [quadratic score solver](invariant-score-counting.md) permits several
of these escapes. In particular its coefficients may vary arbitrarily
with n, and the sector score uses singular matrices.

## 1. Ballot prefixes and an inert insertion

A ballot prefix u of length r and surplus k has nonnegative coordinates,
sum u_i=r+k, and every prefix mass at least its length. The local gate
and its inverse preserve this domain. The inverse gate is

    (a,b) -> (a,b)       if a=0,
             (1,a-1)    if a>0 and b=0,
             (a+1,b-1)  if a>0 and b>0.

Only the middle case decreases a prefix mass; it leaves the processed
occupancy equal to one, so the preceding prefix inequality suffices.
Thus the sweep is a permutation on every fixed-length, fixed-surplus
ballot domain, not only the balanced Catalan domain.

Choose such a u with y=A_r u ending in zero. Choose a Catalan v with
z=A v ending in zero. Then, writing 0^k for k trailing zero cells,

    A(u || v || 0^k) = y || z || 0^k.                   (2)

The full states in (2) are Catalan: u supplies surplus k, v preserves it
at its end, and the trailing zeros consume it. Both internal boundaries
are inert because their post-sweep left occupancy is zero.

For every L>=3, the root block R_L=(L,0^(L-1)) sweeps to
D_L=(L-1,1,0^(L-2)), which also ends in zero. Therefore

    A(u || R_L || v || 0^k) = y || D_L || z || 0^k.     (3)

These are identities on actual Catalan states. The prefixes u need not
be canonical; this is why the all-input invariance hypothesis matters.

## 2. Remove an inserted root algebraically

Set

    X_L=U^L V^L,
    Y_L=U^(L-1) V U V^(L-1),
    C=U^-1 V U V^-1.

Uniform invariance and (3) give

    f(P(u) X_L P(v) V^k)=f(P(y) Y_L P(z) V^k)          (4)

for every L>=3, provided the base width is beyond any exceptional small
widths. The difference in (4) is a polynomial expression in entries of
fixed invertible matrices raised to L. Such a sequence is a matrix
coefficient of a finite direct sum of tensor powers of invertible
matrices. Cayley--Hamilton supplies a linear recurrence with nonzero
constant coefficient. If the sequence vanishes for all sufficiently
large L, that recurrence extends its vanishing to every integer L.

At L=0, X_0=I and Y_0=C. Comparing the extrapolated identity with
invariance in (2) yields

    f(P(y) C P(z) V^k)=f(P(y) P(z) V^k).               (5)

The extrapolation is algebraic. It does not assert a width-zero physical
root insertion or use an inverse physical root block.

## 3. Obtain arbitrary balanced contexts at every height

Let D be the monoid of Dyck-word products. For arbitrary h,g in D and
k>=0, choose y whose word is

    1^k W(h) W(R_M),

and z whose word is W(g) W(R_N), with M,N>=2. Here W(h),W(g) are any
Dyck representatives; the notation does not require a unique one.
The first word is a ballot prefix of surplus k, the second is balanced,
and both end in a zero occupancy. Their inverses u,v exist by section 1.
Taking M,N sufficiently large also makes the base width exceed the
exception threshold in the theorem.

Substitute these choices in (5):

    f(U^k h X_M C g X_N V^k)=f(U^k h X_M g X_N V^k).

Apply the invertible-recurrence argument first to M and then to N,
evaluating both at zero. This gives the central identity

    f(U^k h C g V^k)=f(U^k h g V^k)                    (6)

for every k>=0 and h,g in D. Positive height, supplied by 1^k and closed
by 0^k, is the extra freedom absent from a balanced-prefix insertion.

## 4. Extend the contexts to the balanced normal subgroup

Write H=<U,V>, W=UV, W_j=U^j W U^-j, and

    N=<W_j : j in Z>.

First extend h and g in (6) from D to the subgroup H_0 generated by D.
For fixed a_1,...,a_t in D, the products a_1^(e_1)...a_t^(e_t) belong
to D whenever all e_i are nonnegative. The same recurrence argument
extends the identity to arbitrary integer exponents, one at a time.
Do this independently for both contexts.

For j>=0,

    W_j=X_(j+1) X_j^-1,

so W_j belongs to H_0. Substitute finite products of W_j^e in both
contexts, initially with j>=0 and e arbitrary integers. Since
W_j^e=U^j W^e U^-j, recurrence in each j extends the identity to every
integer index. Hence (6) holds for all h,g in N. Finally recurrence in
k extends it to all integers k as well.

This step does not assume H_0 is normal. It explicitly supplies the
negative conjugates that a Dyck-word monoid alone need not contain.

The subgroup N is normal in H: U shifts the generator indices, W is
in N, and V=U^-1 W. The quotient H/N is cyclic, so H' is contained in
N. Every balanced product belongs to N, since U and V become inverses
in that quotient.

## 5. Eliminate the commutator subgroup without a class function

Every t in H has the form U^k h with h in N. For any z in N, substitute

    g=h^-1 U^-k z V^-k

in (6). This g belongs to N: normality handles U^-k z U^k, while
U^-k V^-k has trivial image in H/N. The resulting identity is

    f((t C t^-1) z)=f(z).                              (7)

Replacing z by the inverse conjugate times z also gives invariance under
inverse conjugates. The normal closure of C in the two-generator group
H is H': imposing C=1 makes U and V commute. Consequently (7) gives

    f(c z)=f(z) for every c in H', z in N.

P(x) and W^n have the same abelianization, since both contain n copies
of each generator. Their quotient lies in H', and W^n belongs to N.
This proves (1), with no conjugacy condition on the readout.

For a finite group, powers are periodic. Each extrapolation above is
therefore obtained by choosing sufficiently large nonnegative exponents
in the desired residue classes. No polynomial assumption on f is
needed. This proves the arbitrary-readout finite-group version.

## 6. Finite reversible features cannot hide a small invariance error

Let U,V lie in a finite group and let f:G->R be a fixed readout. Define

    I_n=sum_(x in C_n) (f(P(Ax))-f(P(x)))^2.

Suppose one base edge x->Ax at width n_0 has nonzero score difference
delta. There is an explicit constant D, depending only on U,V, such that

    I_(n_0+D t) >= 2^t delta^2 for every t>=0.           (8)

To construct D, put M=3*lcm(ord(U),ord(V)), let c=ord(C), and put
q=max(2,c). Then c divides q and every root width aM is at least three.
Its input product X_(aM) is the identity, while its swept product
Y_(aM)=C. Form two blocks with q roots each:

    B_0=R_M || R_(2M) || (R_M)^(q-2),
    B_1=R_(2M) || R_M || (R_M)^(q-2).

They are distinct Catalan blocks of equal width D=M(q+1). Every root
ends in zero after its internal sweep, so all block boundaries are
inert. Both blocks have group product identity before the sweep, and
product C^q=identity afterward; both swept blocks end in zero.

Prepend t independently selected B blocks to x. The 2^t resulting
states are distinct, have width n_0+D t, and retain exactly the same
input and output group products as x->Ax. Each contributes delta^2 to
I at that width. This proves (8) using actual physical states, not
multiple accepting paths or repeated weights.

If log(max(1,I_n))=o(n), equation (8) is impossible for any delta!=0.
Hence all sweep edges have zero error. The arbitrary-readout finite-group
theorem then makes the score constant on each width. In particular, a
fixed collection of permutation-automaton features with any fixed real
decoder cannot meet the fully approximate certificate uniformly: take
their finite direct-product group. Its fixed total error budget forces
exact invariance, while root acceptance and the clock exclude a score
constant on the entire domain.

For that last exclusion, every width n>=4 has a foreign cycle: the
three-state closed cycle through (1,2,1,0) ends in zero throughout, so
it remains an independent balanced prefix after appending 1^(n-4).
It cannot meet R_n. A width-constant score passing the Booleanity and
root checks is at least 3/4 everywhere, so this foreign cycle alone
contributes at least 27/16 to J, exceeding the robust budget 9/8.
For the exactly normalized invariant-score route, it contributes at
least three, exceeding J<1.

The conclusion concerns total squared loss, not average or sampled error.
It also requires fixed generators and a fixed readout across widths;
arbitrary width-dependent models remain outside it.

## 7. Consequences and limits for feature discovery

A fixed linear combination of uniform invertible weighted automata is
again such an automaton, by direct sum. Fixed polynomial combinations
also remain in the class, using tensor products. Neither construction
can yield a nonconstant uniform invariant, regardless of dimension.

Some width dependence is covered too. Suppose coefficient sequences
have representations c_j(n)=a_j T_j^n b_j with fixed invertible T_j.
Attach T_j to each zero-letter transition and the identity to each
one-letter transition, then tensor with the feature automaton. This
realizes c_j(n) times that feature using two fixed invertible matrices.
Thus polynomial, periodic, or exponential-polynomial coefficients arising
from invertible linear recurrences do not bypass the theorem. Arbitrary
width-dependent coefficients remain outside it.

The known sector indicator is nonconstant and uniformly invariant at
even widths. Set it to zero at odd widths. Its 21-state binary automaton
has singular transitions, so it does not contradict the theorem. This
gives a concrete search direction: permit transitions that merge or
discard states, rather than requiring an invertible recurrent encoding.
Singularity is necessary in this uniform architecture, not sufficient
for canonical membership or a subexponential counting construction.

Nor can the polynomial-readout condition simply be dropped over an
infinite group. The invertible integer matrices

    U=[[1,1],[0,1]],       V=[[1,0],[1,1]]

encode distinct positive words distinctly. Right multiplication by U
adds the first column to the second, while V adds the second column to
the first. The last generator can be decoded by componentwise column
comparison and subtraction; determinant one prevents ambiguity.
An arbitrary readout can therefore decode a Dyck word and test its
canonical membership by complete orbit traversal. That defines a
nonconstant uniform invariant, but supplies no efficient readout. It
lies outside the polynomial-readout theorem.

No exponential growth of p_n, complexity conjecture, or ETH assumption
enters any of these conclusions.

## 8. Exact certificates and controls

[invertible_score_obstruction.py](invertible_score_obstruction.py)
constructs and checks the physical positive-height contexts. The
[saved audit](results/uniform-invertible-score-obstruction.json) checks
1,215 such contexts and an explicit degree-20 invertible recurrence for
a polynomial readout that is not conjugacy invariant.

The finite-group calculation covers all 28,224 ordered pairs in
GL(3,F_2), using 197 representatives under simultaneous conjugation of
the **model matrices**, not a conjugacy assumption on the readout. For
each pair it constructs the equivalence relation forced by literal sweep
edges. It compares that relation with the complete finite-group range
of (P(w),(UV)^n) for all Dyck words, computed independently by group
closure. Every required pair is joined by the saved edges. Thus each
completed certificate excludes nonconstant conserved readouts on a
fixed width, even when the readout is an arbitrary lookup table.

All cases complete by width twelve. The search performs 290,511 shared
literal sweeps and saves 19,690 spanning edges. A separate verifier
replays those edges using Catalan unranking and verifies every all-width
range relation, without enumerating full Catalan domains. A capped,
incomplete finite audit is never reported as a completed certificate.

Two explicit polynomial controls show why a finite invariance check
alone must retain its width limit:

* One readout is invariant on every Catalan state through width seven,
  is nonconstant at width four (eleven of fourteen states have value
  one), and fails on a supplied width-eight sweep.
* A degree-nine polynomial with sixteen monomials is zero on every
  Catalan state through width eleven, but fails invariance at width
  twelve. This is a delayed-visibility control, not a successful
  canonical classifier.

Both readouts are explicitly nonclass functions over F_2. Neither is
claimed to satisfy a clock certificate. Further controls verify the
singular sector automaton (transition ranks 6 and 14 in dimension 21),
192 lifted word evaluations for polynomial, periodic, and exponential
width coefficients, and unique decoding of 1,023 positive matrix words.

The error-amplification constructor is checked on all 197 matrix-pair
classes, again covering 28,224 ordered pairs; the largest constructed
padding block has width 504. A scaled error of 1/1000 is copied literally
onto 63 states in families with up to five padding blocks. At nineteen
blocks, the proved family has 524,288 distinct states at width 5,993
and total squared loss at least 8192/15625>1/2. That large family is
counted by the construction proof, not enumerated. A further symbolic
control records 2^1000 states at width 315,008.

```sh
python invertible_score_audit.py results/uniform-invertible-score-obstruction.json
python -m unittest test_invertible_score_obstruction test_uniform_spectral_obstruction test_invariant_score_counter test_local_score_obstruction
```

All 35 focused tests pass. The all-field, all-dimension theorem follows
from sections 1--5; the finite audits are independent controls rather
than extrapolations to untested dimensions or widths.
