# The ordinary and clamped particle sweeps span all constant-column-sum matrices

Take m>=2 particles and any list of positive thresholds ending in
one. This includes the ordinary uniform rule at **every** width.
On the [packed basin](pulse-lift-basins.md) L let F be the position
sweep, H the sweep with the wall at the current last position and
R the packed state. Put N=|L|. For a state map use its linear extension
on the state basis, so that each input **column** contains a single
one.

**Theorem.** Over every field the linear span of all finite words in
F and H, including the empty word, consists of exactly the matrices
whose columns all have the same sum. Its dimension is N²-N+1.

Consequently any nonconstant feature map on L with linear updates
for these two rules has **linearly independent** values. Its dimension
is at least N, hence at least 2^(m-1). With affine updates the values
must be affinely independent and the dimension is at least N-1.
These bounds allow arbitrary nonlinear decoders and arbitrary initial
feature construction, even a different construction at every width.

The rules are the two possible projections of one ordinary particle
sweep on a longer word. The conclusion applies if the same summary
of the prefix updates linearly in either case. It does not require
realizing every control word by a single extension. It leaves open
a method for the canonical trajectory alone, a separate encoding for
each control history, or nonlinear updates. The theorem does not
estimate the length of the canonical period.

## 1. Extracting the parent dynamics at a final tie

Temporarily denote the two m-rank maps by A,B in place of F,H.
Use F,H for the parent with m-1 ranks, whose packed basin is U.
Let e_x denote a state basis vector and define the inclusion J by

    J e_u = e_(u,p(u)),        p(u) = last position of u.

Let P take each tied state back to its parent and vanish on the
other basis vectors. These are exactly the tied states in L by
[the basin criterion](pulse-lift-basins.md). Moreover every A cycle
in L meets the tie section. Otherwise the final gap would always
exceed its threshold and form a permanent barrier. Indeed a gap
of one gives a tie on the next step.

Only ties distinguish A and B since the final threshold is one.
On them B copies the updated parent end while A raises the last
particle, giving a strict gap. Thus

    B J = J H,       P A J = 0,       P J = I,
    D = A J - J H,                    A-B = D P.              (1)

Write E for the span of words in A,B. A parent matrix V admits
a lift if there is a matrix V' in E with

    V' D = D V.

Matrices admitting lifts are closed under sums, scalar multiples
and products, and include the identity. The parent H admits a lift
by (1), since (A-B)D=-D H.

So do all the parent matrices T_j=P A^j J for j>=0. For the
induction, T_0=I and

    T_(j+1) = T_j H + P A^j D.

The final term has lift (A-B) A^j. In particular neither J nor
P itself has to be provided as an operation on features.

## 2. Selecting one parent by its sequence of return durations

Let U_d be the partial permutation on the parent which follows
the first positive A return to a tie when its duration is d,
and vanishes on the other inputs. Each U_d admits a lift by
first-return decomposition,

    T_j = sum_(d=1..j) T_(j-d) U_d,         j>=1.

The sum Q of all U_d is the tie return permutation. This sum is
finite since A is a permutation on L. Its inverse is a positive
power of Q, so the diagonal duration projectors

    E_d = Q^(-1) U_d

also admit lifts. Write d(u) for the duration on input u.

In the first step from a tie, the new parent is H u. Until the
next tie the parent then follows F. Therefore

    Q u = F^(d(u)-1) H u.

Two consequences supply selectors even though H can merge states.

* H restricted to any single duration d is injective, since Q
  is injective. Thus H E_d is a partial injection.
* d(u)=2 exactly when p(H u)=p(u). Indeed the last particle was
  raised to p(u)+1. It copies at the next step exactly in the case
  of equality.

All parent inputs reach their packed state r under H in at most
M=|U| steps. The end p never increases, and before packing every
nonpacked input must have a strict drop somewhere along that path.
Consequently

    (H E_2)^M = e_r e_r^T.

This formula also handles a one-particle parent. For any specified
u follow its H path to r, using at each step H E_d for the
duration of that step's input. The product is a partial injection
sending u to r. Multiplying it on the left by the last displayed
projector gives exactly e_r e_u^T. Thus every such selector admits
a lift.

As a combinatorial consequence the list of durations along H until
first packing uniquely encodes each parent in U. It can be reversed
one letter d at a time by Q^(-1) F^(d-1). Construction still requires
the clocks, including all intervening ordinary waits.

## 3. Lifting selectors and taking differences

For any child x in L choose j>=0 with A^j x=J u, writing J also
for the tied-state inclusion. Take a lift V' of V=e_r e_u^T.
Then

    V' (A-B) A^j = D V P A^j = (e_(A R)-e_R) e_x^T.          (2)

The last equality uses A^j being a permutation, so the selected
tie has only one preimage. This constructs a matrix supported on
just one input column using linear combinations of the two rules.

The vectors W(e_(A R)-e_R) for control words W span all state
differences from R. Indeed any state z in L is obtained as a
word applied to R by [forward reachability](pulse-lift-basins.md#3-two-adjacent-extension-thresholds-suffice).
Writing e_z-e_R as a telescoping sum by removing the rightmost
letter successively gives terms of the indicated form or zero,
since B fixes R.

Multiplying (2) on the left by words and taking linear combinations
now gives every matrix with each column sum zero. Adding scalar
multiples of the identity gives exactly the stated algebra, since
each deterministic map has unit column sums. There are N-1
independent column-sum constraints over every field.

For the feature claim let V have the feature values as its columns.
Any relation among them is a vector in its kernel. The linear update
hypothesis makes this kernel invariant under the whole algebra.
Selecting any nonzero coefficient of a nonzero relation using (2)
would put every state difference in the kernel. This forces the
feature map to be constant. The affine claim follows by appending
a constant coordinate. Finally all choices of successive gaps
between zero and their respective thresholds belong to L, giving
the asserted exponential lower bound on N.

## 4. Finite checks

The [verification code](../../../pulse_lift_span.py) computes actual span
dimensions over the binary field by closing a basis under right
products. It also constructs the duration codes by literal tie
returns. Run `python -m unittest pulse_lift_span_tests` for direct
span dimensions, duration-code uniqueness, the tied-state matrix
identities, the injectivity within each label and coverage of the
packed basin by section excursions. The proof in Sections 1–3
works independently of those computations.
