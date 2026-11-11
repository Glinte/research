# Uniform two-generator spectral invariants are constant in every dimension

The later [positive-height context theorem](uniform-invertible-score-obstruction.md)
removes the class-function hypothesis: any fixed polynomial readout of
fixed invertible U,V is width-only if it is sweep-invariant on all
Catalan inputs at all sufficiently large widths. Its finite-group
version permits any readout. For fixed real finite-group readouts, an
exponential replication of any defect also excludes nontrivial scores
with subexponential total invariance loss. The proof below remains a
valid specialized argument for spectral/class-function readouts.

**Theorem.** Fix a field K, a finite dimension d, invertible matrices
U,V in GL_d(K), and a polynomial class function f on matrices. None of
these may depend on the width. For a Catalan state x of width n put

    P(x) = U^(x_1) V U^(x_2) V ... U^(x_n) V.

If `f(P(Ax))=f(P(x))` for every Catalan state at every width, then

    f(P(x)) = f((UV)^n)                                      (1)

for every x of width n. Thus the conserved quantity is constant on C_n.

In particular, this applies to trace, traces of powers, and every
characteristic-polynomial coefficient. If the spectrum is conserved,
the entire characteristic polynomial is independent of x. The theorem
holds in every characteristic and over rational-function fields with
spectral parameters. Increasing the fixed matrix dimension does not
rescue this uniform power-word invariant language.

There is a stronger finite-group version: for any fixed elements U,V of
a finite group and any conjugacy-invariant readout f, all-width sweep
invariance forces (1). The readout can be the whole conjugacy class,
not just a polynomial character.

This is a restriction on an invariant construction, **not** a general
counting lower bound. Width-dependent matrices or readouts, singular
factors, arbitrary local factors M(a), position-dependent factors,
nonpolynomial readouts over infinite groups, and embeddings with
nonconserved spectra remain outside the theorem. Invariance restricted
to canonical root cycles is also outside the all-dimension argument:
its padded states R_L||x need not be canonical. The known
position-dependent 12- and 24-dimensional spectral controls are therefore
unaffected. No exponential canonical-period growth is assumed.

The subsequent [canonical-only result](canonical-spectral-obstruction.md)
uses just the first root edge. It forces unitary factors to commute from
trace conservation through width d^2, and Hermitian factors from width
two alone. General invertible factors with conserved full spectra must
have a unipotent commutator. This is a separate, narrower-readout theorem;
it does not remove the all-input hypothesis for arbitrary polynomial f
in the theorem above.

## 1. Extrapolation of invertible matrix powers

We use a simple algebraic lemma, in place of a limiting or positivity
argument.

**Lemma.** Let F(t) be a scalar expression polynomial in the entries of
finitely many fixed invertible matrices raised to the integer power t,
with arbitrary fixed matrices and coefficients interspersed. Inverse
powers are allowed by including an inverse matrix among the fixed
matrices. If F(t)=0 for every sufficiently large nonnegative integer t,
then F(t)=0 for every integer t.

Every monomial is a matrix coefficient of a tensor product T raised to
t. The product rule `(X tensor Y)^t = X^t tensor Y^t` applies to negative
as well as positive integers because the factors are invertible. A finite
sum of monomials is a matrix coefficient of an invertible block-diagonal
matrix. Constant terms use a one-dimensional identity block.

By Cayley--Hamilton, its coefficient sequence satisfies a finite linear
recurrence with nonzero constant coefficient. Consecutive zeros can
therefore be propagated backward indefinitely. This proves the lemma
over any field, including finite fields and positive characteristic.
The same reasoning applies to several integer parameters one at a time.
No assertion about the size of the resulting tensor representation is
needed: this is an identity argument, not an efficient constructor.

## 2. A long root prefix extracts a commutator

For L>=3 and any Catalan x, the first sweep of the root prefix R_L has
terminal zero, so its interface with x is inert:

    A(R_L || x) = (L-1,1,0^(L-2)) || A(x).                   (2)

The empty x is allowed. The assumed invariant at width L+|x| gives

    f(U^L V^L P(x))
      = f(U^(L-1) V U V^(L-1) P(Ax)).                      (3)

The difference is an expression of the kind in the lemma, as a function
of L, and vanishes for every L>=3. Evaluate its algebraic continuation
at L=0. With

    C = U^-1 V U V^-1,

equation (3) gives `f(P(x))=f(C P(Ax))`. Since A permutes C_n and
f(P(Ax))=f(P(x)), we obtain

    f(C g) = f(g)                                            (4)

for every product g represented by a Dyck word, including the empty
product. Here U is the up-step letter and V the down-step letter.

This is why uniformity across widths and invertibility matter. The
padding width L varies while U,V,f stay fixed. Equation (3) is only
asserted for actual positive-width states; its evaluation at zero is
justified by the invertible recurrence, not by a fictitious width-zero
root transition.

## 3. Extend the identity to the needed subgroup

Let D be the monoid of Dyck-word products and H_0 the subgroup it
generates. For any fixed s_1,...,s_r in D, equation (4) holds with

    g = s_1^(e_1) ... s_r^(e_r)

whenever every e_i is nonnegative: concatenating and repeating Dyck words
still gives a Dyck word. Apply the lemma to one exponent at a time.
Equation (4) then holds for every integer tuple, hence every g in H_0.

Write W=UV and, for an arbitrary integer k, set

    W_k = U^k W U^-k.

For k>=0 these elements belong to H_0, since

    W_k = (U^(k+1) V^(k+1)) (U^k V^k)^-1.                  (5)

Both parenthesized products are Dyck-root words. Consequently (4) holds
at every product `W_(k_1)^(e_1) ... W_(k_r)^(e_r)` for nonnegative k_i
and arbitrary fixed integer e_i. Apply the lemma to the k_i one at a
time, using

    W_k^e = U^k W^e U^-k.

Thus (4) holds throughout

    N = subgroup generated by {W_k : k in Z}.                (6)

This step is essential. The subgroup H_0 need not be normal in an
infinite two-generator group; positive conjugations alone must not be
silently treated as negative ones. The recurrence supplies exactly the
additional functional identities that are needed on N.

Let H be the group generated by U,V. Conjugation by U shifts the index
of W_k, so N is stable under U and U^-1. It contains W, and
`V=U^-1 W`, so N is normal in H. The quotient H/N is cyclic, generated
by the image of U with V its inverse. Therefore the commutator subgroup
H' is contained in N.

Every balanced word product of semilength n has the same image in H/N
as the identity, so P(x) and W^n both belong to N. One can also see this
directly by following the word's height: each down-step from height h
contributes the factor W_(h-1).

## 4. Conjugacy invariance removes the entire commutator subgroup

Since C lies in H', it lies in N. For h in H and g in N, normality of N,
equation (4), and the class-function property give

    f((h C h^-1) g)
      = f(C h^-1 g h)
      = f(h^-1 g h)
      = f(g).                                               (7)

The same holds for inverse conjugates: substitute their inverse times
g into the already established identity. It therefore holds for every
product of conjugates of C and C^-1.

The normal closure of C in the two-generator group H is exactly H'.
Indeed C is a commutator, and imposing C=1 makes U and V commute, so
the corresponding quotient is abelian. Hence f is unchanged by left
multiplication by any member of H' on the domain N.

Finally P(x) and W^n have identical exponent sums n,n in U,V. Their
ratio belongs to H', even if H has additional relations. Both elements
lie in N, so (7) yields (1), completing the proof.

## 5. Finite-group version

For a finite group, every parameterized expression used above is periodic
in its integer parameter. An identity holding at all nonnegative values
therefore holds at negative values too. This replaces every application
of the polynomial recurrence lemma, so f can be any class function.
The remainder of the proof is identical.

In particular, a finite-group encoding cannot conserve an informative
conjugacy class in this uniform power-word form. The argument does not
assume that group elements commute, or infer the group result merely
from abelianization. It first proves actual readout invariance under
each conjugate of C, then uses the commutator subgroup.

## 6. Verification and scope controls

The [finite audit](uniform_spectral_obstruction.py) uses GL(3,F_2) as
an independent higher-dimensional control. It groups ordered pairs by
simultaneous conjugacy. For each pair it constructs the complete finite
set of possible pairs

    (P(w), (UV)^n), for Dyck words w of semilength n.

This set is the subgroup generated by
`(U^k (UV) U^-k, UV)` for k modulo the order of U. To justify the
constructor, the image of the Dyck monoid in a finite group is already
a subgroup. Nesting a word corresponds to conjugating its first
coordinate by U and multiplying by `(UV,UV)`. Conversely the positive
conjugate generators follow from (5), with the second coordinate
retaining the semilength. Thus the finite closure covers all widths,
not merely the short words used to find counterexamples.

Pairs whose spectra are constant on this complete set are certified
constant at every width. Each remaining pair is supplied with an
explicit literal sweep that changes its characteristic polynomial.
The result is saved in [the audit artifact](results/uniform-spectral-obstruction.json).
GL(3,F_2) has 168 matrices and 28224 ordered pairs, falling into 197
simultaneous-conjugacy classes. Exactly 2856 pairs have an all-width
constant spectrum. Of the other 25368 pairs, 19320 fail already at
width two and 6048 first fail at width three. Each representative has a
stored concrete sweep witness; no pair is left undecided in this audit.

Seven tests check the physical padding identity on arbitrary small
Catalan tails, the tensor recurrence at positive and negative indices,
the group factorization identities, and the saved exhaustive classification.
An independent closure procedure using only the Dyck grammar (empty word,
concatenation, and nesting) agrees with the generator constructor at every
range size encountered, including the largest range of 1176 pairs.
Literal integer matrix products and characteristic polynomials, reduced
modulo two only at the end, independently verify the finite witnesses.
Noncommuting upper-unitriangular factors give a positive constant-spectrum
control: the theorem does not require U,V themselves to commute.

The audit also records a separate discovery observation: through width
12, sweeps and rotations at balanced cuts connect all Catalan states.
At those fixed widths, any cyclic readout invariant under A is therefore
constant, even outside the power-word matrix language. **No all-width
connectivity theorem is claimed.** The proof above instead uses padding,
polynomial extrapolation, and group identities.

This extends the earlier [2x2 theorem](spectral-matrix-embeddings.md),
which also allowed singular factors and needed only the width-two
constraint, hence applied even to canonical-only invariance. The new
theorem allows every fixed finite dimension but
requires invertibility and invariance across all widths. It does not
assert simultaneous triangularizability in higher dimension.

```sh
python -m unittest test_uniform_spectral_obstruction
python uniform_spectral_obstruction.py results/uniform-spectral-obstruction.json
```

For the counting project, this rules out another substantial proposed
invariant language. It leaves the long deletion-time problem open and
does not establish impossibility of subexponential pulse counting.
