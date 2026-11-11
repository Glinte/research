# Spectral matrix encodings: one obstruction and a positive control

The ordered-product theorem excludes an informative **exactly conserved
full product** of prefix-edge group labels. It does not exclude a product
whose spectrum is conserved. This note establishes two results within
that remaining direction:

1. A uniform two-generator 2x2 encoding `M(a)=U^a V` cannot have an
   informative trace invariant. The obstruction holds over every field,
   including rational-function fields with a spectral parameter.
2. Position-dependent invertible 12x12 factors have a nonconstant conserved
   characteristic polynomial, encoding the already-known first-three-cell
   color. This is a positive control, not a new invariant or fast counter.

Thus spectral invariant discovery is a nonempty target, but its simplest
uniform 2x2 power-word realization is exhausted by a direct theorem.

The subsequent [all-dimension theorem](uniform-spectral-obstruction.md)
now excludes informative conserved polynomial class functions in this
uniform power-word language for fixed **invertible** U,V of any finite
dimension over any field. It uses invariance on all Catalan states across
all widths, root-prefix padding, and an invertible recurrence argument.
The 2x2 result below retains its stronger singular-factor and width-two-only
scope. Position-dependent spectral encodings remain outside both results.

The subsequent [invertible-score theorem](uniform-invertible-score-obstruction.md)
also removes the class-function restriction. Uniform invertible letter
matrices with any polynomial readout cannot yield a nonconstant conserved
score across all large Catalan widths. Finite-group models with any fixed
real readout fail even the relaxed total-error target unless they are
exactly invariant and width-only. Singular or position-dependent models
and arbitrary width-dependent parameters remain outside those results.

The [canonical-only extension](canonical-spectral-obstruction.md) also
excludes informative conserved traces and full spectra for fixed unitary
or Hermitian factors in every dimension. Its tests use only first root
steps, with no arbitrary padded contexts. For general invertible factors,
it instead extracts a necessary unipotent-commutator condition, leaving
the general nonunitary canonical case open.

## 1. The uniform two-generator obstruction

Fix two 2x2 matrices U,V over a field K, independently of n, and define

    P_n(x) = U^(x_0) V U^(x_1) V ... U^(x_(n-1)) V.

Invertibility is not needed for this theorem. Suppose even just that
`trace(P_2(x))` is invariant on C_2. Since its two states 20 and 11 form
one cycle, this forces

    trace(U^2 V^2) = trace(U V U V).                 (1)

**Lemma.** Equation (1) implies that U,V are simultaneously triangularizable
over the algebraic closure of K.

If U is scalar, triangularize V. If U has distinct eigenvalues a,d, put
U=diag(a,d), V=[[p,q],[r,s]]. Direct multiplication gives

    trace(U^2 V^2) - trace(U V U V) = (a-d)^2 q r.

Thus q=0 or r=0, and the pair is simultaneously lower or upper triangular.
If U has a repeated eigenvalue and is not scalar, put
U=[[a,1],[0,a]]. The same difference is `-r^2`, so r=0 and V is upper
triangular. These cases cover every 2x2 matrix over the algebraic closure,
in every characteristic. This is a field argument; rings with nonzero
nilpotent scalars are outside the claim.

Now each diagonal entry of P_n(x) is a product of n copies of one diagonal
entry of U and n copies of one of V, because sum x_i=n. Therefore

    trace(P_n(x)) = (u_11 v_11)^n + (u_22 v_22)^n

is independent of x. Determinant is likewise independent of x, so the
whole characteristic polynomial is constant on C_n. The matrices need
not commute; simultaneous triangularization suffices.

Consequently no choice of this fixed pair can yield a nontrivial all-width
trace invariant, even if invariance is requested only on each canonical
root cycle. Width-dependent pairs, more general M(a), position/prefix
dependence, higher dimension, and other readouts remain outside this result.

As a simple failed candidate, upper and lower unit shears give traces 6
and 7 on 20 and 11. The [audit](matrix_spectral_controls.py) additionally
checks every pair in SL2(F_2) and SL2(F_3): 18 of 36 and 168 of 576 pairs
pass (1), respectively, and every passing pair has constant trace on all
C_n through n=6. Those checks support the implementation; the all-field
statement follows from the two-case proof above.

## 2. A spectral encoding of the known color

Let E_ij denote the elementary matrix and define the 4x4 block

    B(f,g,h) = (I+f E_12)(I+g E_23)(I+h E_34)(I+E_41).

Every factor has determinant one. Direct multiplication gives

    B = [[1+fgh, f, fg, fgh],
         [gh,    1, g,  gh ],
         [h,     0, 1,  h  ],
         [1,     0, 0,  1  ]].

Expanding its determinant yields

    det(lambda I-B) = (lambda-1)^4 - fgh lambda^3.   (2)

For the first three cells (a,b,c), take three such blocks with parameters

    (1_[a=1],  1_[b>=2], 1_[c>0]),
    (1_[a>=3], 1_[b=0],  1_[c>0]),
    (1_[a>=2], 1_[b>=2], 1).

Their products q_1,q_2,q_3 are mutually exclusive Boolean values, and
q_1+q_2+q_3 equals the established color chi(a,b,c). Put the blocks on the
diagonal to obtain P(x) of dimension 12. Writing F=(lambda-1)^4, equation
(2) gives

    det(lambda I-P(x)) = F^2 (F - chi(x) lambda^3),
    trace(P(x)) = 12 + chi(x).

Both quantities are conserved under A for every n>=3 because chi is.
They distinguish the two colors wherever both occur.

This is genuinely an ordered product of factors that each read one cell.
At position zero take the block diagonal of the three `I+f E_12` factors;
at position one take the `I+g E_23` factors; at position two take the
`I+h E_34` factors. Later positions contribute identities, with the three
closing `I+E_41` factors multiplied into the final position. When n=3,
the final factor contains both the h and closing factors. Every local
factor is invertible, and the construction works over any field.

The full matrix is not invariant and need not even stay in one conjugacy
class. On the consecutive states 111 and 201, both characteristic
polynomials are `(lambda-1)^12`, but `rank(P-I)` is respectively 7 and 8.
Since rank is preserved under conjugation, these matrices are not conjugate.
Thus a claim that the construction supplies a conjugacy update would be
false; it preserves spectrum alone.

## 3. What this contributes to counting

The positive control changes the representation of an existing invariant;
it adds no invariant information. The root has chi=0. Its spectral level
set still contains

    C_(n-1) + 3 C_(n-2) ~ (7/16) C_n

states, by the known color-domain formula. At n=5 this set has 29 states
and three separate cycles of lengths 5,11,13. The root cycle is the last
one. Therefore its cardinality is not the root period.

A new spectral candidate should be checked for additional distinctions
inside these known color classes, or for a genuinely simpler law for
iterating its matrix/state coordinates. Merely encoding chi in a larger
matrix is not progress toward a smaller counting complexity. Any useful
new representation must include a controlled constructor and enough
information to recover the pulse count, including the midpoint correction.

## 4. Verification

The [result artifact](results/matrix-spectral-controls.json) contains all
eight Boolean block matrices and their independently computed characteristic
polynomials, the nonconjugacy witness, and the finite-field audits.
It checks spectral preservation on all 23,710 Catalan states of lengths
3--10, and verifies the literal factor product on all 193 states at 3--6.
Tests also check (2) for 64 signed integer triples, so they do not merely
repeat the Boolean color formula. The algebraic identity (2) and the
previous all-length color proof establish the general positive control.

```sh
python -m unittest test_matrix_spectral_controls -v
python matrix_spectral_controls.py results/matrix-spectral-controls.json
```

The original subexponential counting objective remains open.

The subsequent [exact cubic search](cubic-boolean-invariants.md) recovers
a second four-cell bit and combines it with chi in a 24x24 spectral
encoding. Its root level set is exactly the known three-coordinate tower
restriction, so it passes another recovery control without a new reduction.

