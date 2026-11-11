# Canonical root edges obstruct unitary spectral invariants

The preceding [uniform spectral theorem](uniform-spectral-obstruction.md)
requires invariance on every Catalan state. The results here use only
the **first step from canonical roots**, with the same local matrices
at each tested width. They therefore also apply when invariance is
required only on the canonical cycles.

For fixed U,V define `P(x)=U^(x_1)V ... U^(x_n)V` as before.

* If U,V are complex unitary matrices of dimension d, conservation of
  trace on the first root edge at widths 2,...,d^2 forces **UV=VU**.
  Orthogonal matrices and simultaneous changes of basis are included.
* For arbitrary invertible matrices over any field, conservation of the
  full spectrum on these edges through width
  `binom(d,floor(d/2))^2` forces the group commutator
  `C=U^-1 V U V^-1` to be **unipotent**. If C is diagonalizable over the
  algebraic closure, it must be the identity, so U,V commute.
* If U,V are Hermitian, the single width-two root edge forces commutation
  from trace conservation. This case does not require invertibility.

When U,V commute, the full product is `U^n V^n` at every width-n state.
Such an encoding contains no state information at all. A conserved trace
or full spectrum in these classes therefore cannot help distinguish the
canonical orbit or count it.

This does not exclude arbitrary polynomial spectral readouts, general
nonunitary canonical-only constructions with nonidentity unipotent
commutators, width-dependent factors, or position-dependent encodings.
It is not a general counting lower bound. In particular, the unitary
claim is about the two local factors, not every possible use of unitary
operators in a counting algorithm.

## 1. The first root edge is enough to extract the commutator

For n>=2 the literal first root image is

    R_n = (n,0,...,0),
    A R_n = (n-1,1,0,...,0).

Its two products are

    P(R_n) = U^n V^n,
    P(A R_n) = U^(n-1) V U V^(n-1) = U^n C V^n.             (1)

This requires no orbit constructor, padded noncanonical input, or
invariance assumption at other states. In particular, it avoids the
noncanonical R_L||x inputs used by the preceding theorem.

For trace, let

    a_n = trace(U^n (I-C) V^n).                              (2)

This is a matrix coefficient of `(U tensor V)^n`, hence satisfies an
invertible linear recurrence of order at most d^2. The argument is the
Cayley--Hamilton extrapolation lemma in the preceding proof. Also a_1=0
automatically: the two products in (1) at formal index one are UV and VU,
which have equal trace.

If the actual root-edge tests at n=2,...,d^2 all vanish, we have d^2
consecutive zero values a_1,...,a_(d^2). The nonzero constant coefficient
of the recurrence forces a_0=0. Consequently

    trace(C) = d.                                           (3)

The scalar case d=1 has an empty test list and is already commutative.
There is no claim that the d^2 bound is optimal.

## 2. Full spectrum gives unipotence over every field

For 1<=k<=d let r_k=binom(d,k), and apply the same reasoning to the
k-th exterior powers. The elementary symmetric coefficient e_k of the
eigenvalues satisfies

    e_k(X) = trace(exterior^k X),
    exterior^k(XY) = (exterior^k X)(exterior^k Y).

Thus the k-th coefficient difference on the root edge is

    a_(n,k) = trace((exterior^k U)^n
                       (I-exterior^k C)
                       (exterior^k V)^n).

Its recurrence order is at most r_k^2, since the exterior-power matrices
have dimension r_k. Its value at n=1 is again zero: UV and VU are
conjugate when U is invertible. Testing full spectra through the largest
of the r_k^2 therefore gives

    e_k(C) = r_k  for every k.

The characteristic polynomial of C is `(lambda-1)^d`, including in
positive characteristic. Cayley--Hamilton gives `(C-I)^d=0`. This
proves unipotence without a diagonalizability assumption. If C is also
diagonalizable, all its diagonal eigenvalues are one and C=I.

The recurrence bounds are finite necessary certificates, not a method
for computing the Snaperz period. The matrix size and the same pair U,V
must be fixed across all the tested widths.

## 3. Unitary factors: trace already forces commutation

For unitary U,V the commutator C is unitary. More directly,

    ||UV-VU||_F^2 = 2d - 2 Re trace(C).                      (4)

Equation (3) makes the right side zero, proving UV=VU. This uses only
trace and the d^2 root-edge certificate, so full characteristic-polynomial
checks are unnecessary in this case. If a common change of basis makes
U,V unitary, apply the argument in that basis; trace is unchanged.

A finite-group counterpart is even simpler when the readout is the
whole group conjugacy class. Choose n>=2 divisible by the orders of U
and V. The root product in (1) is the identity and its first image is C.
Conservation of conjugacy class forces C to be conjugate to the identity,
hence C=1 and U,V commute. This does not claim that an arbitrary coarse
class function distinguishes C from the identity.

## 4. Hermitian factors: one width suffices

For Hermitian U,V, the width-two roots 20 and 11 give the trace difference

    trace(U^2 V^2) - trace(U V U V)
       = (1/2) ||UV-VU||_F^2.                               (5)

Indeed UV-VU is skew-Hermitian, and expansion of its square under the
trace gives the identity. Equality on this root edge therefore forces
commutation in every dimension, including for singular Hermitian factors.

Individual diagonalizability of U and V is not a substitute for either
the Hermitian or the unitary hypotheses. The general result in Section 2
requires diagonalizability of their **commutator** to infer commutation.

## 5. Necessary conditions are not sufficient in the general case

For example, over the rationals take

    U = I + E_12,  V = I + E_23  in dimension three.

Then C=I-E_13 is a nonidentity unipotent matrix. The factors do not
commute. Every product remains upper unitriangular, so its characteristic
polynomial is nevertheless `(lambda-1)^3`. This is a constant-spectrum
control, not a useful invariant and not a counterexample to the theorem.

The finite-field audit supplies a different control: many pairs have a
unipotent commutator but still change spectrum on a canonical root edge.
Unipotence alone does not certify any conserved quantity.

## 6. A uniform approximate version for unitary trace models

Suppose U,V are fixed unitary matrices and the unnormalized trace error
on **every** first root edge, at every width n>=2, is at most epsilon.
There are arbitrarily large positive integers n for which U^n and V^n
are simultaneously arbitrarily close to the identity. To see this,
diagonalize each unitary matrix separately and apply the pigeonhole
principle to sufficiently fine boxes for the finitely many eigenvalue
phases. Differences of two powers give arbitrarily accurate simultaneous
returns. If the resulting return indices stay bounded, an exact common
period exists and its arbitrarily large multiples give the same conclusion.

Along those indices, (2) converges to a_0. Hence |d-trace(C)|<=epsilon,
and (4) gives

    ||UV-VU||_F <= sqrt(2 epsilon).                          (6)

If errors are measured using trace/d, replace epsilon by d epsilon.
Moving all U letters left in a width-n Dyck word takes at most
n(n-1)/2 adjacent VU-to-UV swaps. Unitary multiplication preserves
Frobenius norm, so telescoping those swaps bounds the normalized trace
variation across any two width-n words by

    n(n-1) sqrt(2 epsilon),                                 (7)

where epsilon is the normalized root-edge error. The bound from one
word to the sorted root product has half this value.

This is a uniform-error theorem, not an inference from a finite training
loss. It gives a constraint on unitary invariant-learning proposals;
it neither proves proximity to an exactly commuting pair nor supplies
an approximate or exact pulse counter.

## 7. Exact audits

The [audit](canonical_spectral_obstruction.py) exhausts every ordered pair
of signed permutation matrices in dimensions two, three, and four. These
are integral orthogonal matrices, so all checks are exact. Every
noncommuting pair fails a canonical first-root-step trace check within
the proved d^2 bound. The artifact records a witness for every failure
width, including cases that pass width two but fail later.

It also exhausts GL(3,F_2) pairs up to simultaneous conjugacy, compares
their first root edges through width nine, and independently checks the
entire finite Dyck-product range using the preceding constructor. All
survivors in this particular finite group have constant spectra at every
width. This is a finite-class result, not an all-dimension nonunitary
classification.

[Saved results](results/canonical-spectral-obstruction.json) retain all
counts and explicit controls. The tests additionally check the exterior
power recurrence against literal matrix products, the norm identities,
and a noncommuting unipotent control.

```sh
python -m unittest test_canonical_spectral_obstruction
python canonical_spectral_obstruction.py results/canonical-spectral-obstruction.json
```

The original subexponential counting goal remains open. These results
close the canonical-only escape for unitary/orthogonal and Hermitian
local spectral models. A surviving nonunitary uniform proposal must
explain how it uses the remaining unipotent-commutator possibility, or
change the factor language or width dependence.
