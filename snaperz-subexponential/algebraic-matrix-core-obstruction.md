# Implicit tensor features do not give a small shared matrix model

A large feature space can sometimes be powered through a much smaller
matrix. For example, tensor, symmetric, and exterior powers satisfy
rho(U)^t=rho(U^t). This is a potential escape from a bound on the number
of explicit feature coordinates: the large matrix rho(U) need not be
written down. This note tests that escape for a shared model of the full
and tail Snaperz sweeps.

**Theorem.** Let N=|C_n|, suppose <A_n,P_n> contains Alt(N), and let
N>=74. Suppose a complex linear algebraic group G contained in GL_d(C)
acts regularly on an algebraic variety Y. Assume an arbitrary nonconstant
map phi:C_n->Y(C) and two elements a,p of G satisfy

    phi(A_n x)=a.phi(x),       phi(P_n x)=p.phi(x)             (1)

for every Catalan state x. Then

    d >= N-1.                                                (2)

There is no bound on the dimension of Y, the degrees in its action, or
the complexity of phi or its decoder. The generated matrix group may
be infinite. Coefficients may be arbitrary complex numbers. In particular,
an arbitrarily large implicit tensor representation cannot reduce the
degree d of the underlying matrices below the Catalan bound.

The [two-sweep group theorem](sweep-tail-group.md) supplies the alternating
containment at every sufficiently large n. Consequently this class needs
d=exp(Omega(n)) without any hypothesis on the canonical period p_n.
This excludes a shared, full-domain model controlled by explicitly small
matrices. A-only, canonical-only, nonalgebraic, and nonperiodic latent
models remain outside the theorem. No general counting lower bound or
subexponential canonical counter follows.

## 1. Finite encoded dynamics forces a finite component quotient

First phi is injective. Equality of its values defines an equivalence
relation invariant under A_n and P_n. Their action on the image is
invertible, so the relation is also invariant under the generated group.
Alt(N) is two-transitive. Any pair of distinct equivalent points would
therefore make all distinct pairs equivalent, making phi constant.

Put S=phi(C_n), and let H be the Zariski closure of <a,p> inside G.
For any s in S, the inverse image of the finite closed set S under the
regular orbit map h->h.s is closed in H and contains the dense subgroup
<a,p>. Thus H preserves S. Since each h is invertible, its action on S
is a permutation. The resulting finite image K satisfies

    Alt(N) <= K <= Sym(N).

The connected component H^0 fixes every point of S: a connected variety
has a connected image, while a finite set of distinct complex points is
discrete in its induced Zariski topology. Therefore the permutation
action factors through the finite component group H/H^0.

This does not assert that H or <a,p> is finite. The connected part may
be large and act nontrivially elsewhere on Y. It is only invisible on
the finite encoded domain.

## 2. A finite subgroup carries the same permutation action

[Borel and Serre, Lemma 5.11, p. 152](https://www.college-de-france.fr/media/jean-pierre-serre/UPL6720771035987925133_Borel_Serre_Theoremes_de_finitude.pdf)
prove that a complex linear algebraic group has a finite subgroup
meeting every connected component. Apply this to H to obtain F<=H.
Since H^0 fixes S, restriction of F to S is onto K.

The finite subgroup need not lie in the original discrete group <a,p>.
That is harmless: it lies in H<=G, where the same regular action is
defined. No construction of F is needed for the representation bound.

Use the characteristic-zero Jordan bound of
[Collins](https://doi.org/10.1515/JGT.2007.032): a finite subgroup of
GL_D(C), for D>=71, has an abelian normal subgroup of index at most
(D+1)!. The author restates this characteristic-zero result in the
[introduction of his subsequent paper](https://arxiv.org/pdf/0709.3245).
We conservatively pad to D=max(d,72), avoiding any small-degree cases.
Padding F by identity coordinates preserves faithfulness. Hence there
is an abelian normal subgroup B of F with

    [F:B] <= (max(d,72)+1)!.

Its image in K is an abelian normal subgroup. For N>=5, neither Alt(N)
nor Sym(N) has a nontrivial abelian normal subgroup. Since those are the
only possibilities for K, B lies in the kernel of F->K. Consequently

    N!/2 <= |K| <= [F:B] <= (max(d,72)+1)!.                 (3)

If N>=74 and d<=N-2, put D=max(d,72)<=N-2. Then
N!/2 >= (D+2)!/2 > (D+1)!, contradicting (3). This proves (2).
The factorial comparison is symbolic; neither N! nor F is enumerated.

These are two different external inputs: component lifting from
Borel--Serre, and a bound for finite complex linear groups from Collins.
The latter uses the classification of finite simple groups. Neither is
the prime-cycle theorem also called Jordan's theorem in the earlier
Snaperz group calculation.

## 3. What is covered by an implicit representation

Let U,V be d-by-d matrices and let rho be any algebraic representation
of an algebraic subgroup of GL_d containing them. It may be constructed
using tensor products, arbitrary tensor powers, symmetric or exterior
powers, duals, direct sums, or invariant subquotients. The feature space
can have any finite dimension. If a nonconstant encoding intertwines
A_n,P_n with rho(U),rho(V), the theorem bounds **d**, not just the feature
dimension.

Projective actions, Grassmannian actions, and other regular algebraic
actions are covered as well. No affine coordinate chart or linear decoder
is required. For several independent matrix factors of degrees d_i,
their product group embeds block-diagonally in GL_(sum d_i); thus the
same conclusion applies to their total degree. An affine matrix group
in d variables embeds in GL_(d+1), giving d>=N-2 in that convention.

For a literal tensor representation, (1) would imply

    phi(A_n^t x)=rho(U^t) phi(x).

Matrix powering could then be done with O(log(t+1)) matrix products.
The new obstruction is that its matrix degree is already exponential
under the shared full-domain contract. It does not charge the tensor's
possibly enormous coordinate count or assume those coordinates were
materialized. State encoding, decoding, and period discovery would still
need their own algorithms even in a class where a small matrix exists.

This does not cover a general succinct matrix of Catalan degree whose
entries are accessed by a circuit. That is the large underlying matrix
itself, rather than a representation induced from a smaller matrix
group. It also does not cover arbitrary tensor networks whose updates
are not one common algebraic group action of the stated degree.

## 4. Sharpness even for an infinite ambient group

For any permutations alpha,beta of N>=3 points, take the simplex vectors
in C^(N-1):

    v_i=e_i, 0<=i<N-1;       v_(N-1)=-(1,...,1).

Their only linear dependence is sum_i v_i=0. Every permutation sigma
therefore induces a unique invertible matrix T_sigma with
T_sigma v_i=v_sigma(i), and T_sigma T_tau=T_(sigma tau).
This is the usual degree-N-1 representation of Sym(N).

On projective space Y=P^(N-2), the N points [v_i] are distinct. Set

    a=2 T_alpha,       p=3 T_beta.

These matrices induce the desired permutations on the N projective
points. Their generated group is infinite: if alpha has finite order r,
then a^r=2^r I, an element of infinite order. Its closure lies in the
linear algebraic group C^* T_(Sym(N)). Scalar matrices form a connected
subgroup acting trivially on Y, precisely the invisible component
allowed in the proof.

Taking alpha=A_n and beta=P_n gives a model at d=N-1. Thus the lower
bound is attained, including within models whose generating matrices
have infinite order. This construction uses the full N-point permutation
description; it is a sharpness control, not a fast Snaperz constructor.

## 5. Scope controls and research decision

Large feature dimension alone is no obstruction. In degree two, the
matrices

    U=[[0,-1],[1,-1]],       V=[[0,1],[1,0]]

permute the three simplex vectors and generate S_3. Every positive symmetric
power gives an exact finite model of that same three-point action.
An odd-degree Veronese feature map remains injective and can have
arbitrarily large degree. It is still controlled by two-by-two matrices.
The theorem's large alternating quotient, not merely a high tensor
degree or a long supplied exponent, is the obstruction.

The finite latent-state assumption also matters. The unipotent matrix
[[1,1],[0,1]] sends (t,1) to (t+1,1); a supplied modulo-q decoder yields
a q-periodic output on an infinite latent orbit. This is not a map phi
intertwining a finite state permutation as in (1). It does not construct
an unknown q from a Snaperz width.

The [compact polynomial lift](finite-polynomial-group-obstruction.md)
is another legitimate escape: it uses polynomial automorphisms, with no
small underlying matrix group whose regular action supplies all their
compositions. Its infinite group is not enough to put it inside the
present contract. The separate global-power degree obstruction remains
the relevant result for that particular lift.

Close the attempt to repair shared linear models by implicit algebraic
features over a small complex matrix group. Increasing tensor degree,
changing the variety, or allowing infinite-order base matrices cannot
meet that contract in subexponential explicit matrix degree. Single-map
canonical constructions and nonalgebraic arithmetic return rules remain
outside the theorem. No shortened canonical return computation has
been constructed in this attempt.

## 6. Reproduction and limits of verification

Run from this directory:

```sh
python -m unittest test_algebraic_matrix_core.py
python algebraic_matrix_core_audit.py results/algebraic-matrix-core.json
```

The six tests check the symbolic factorial comparison against 43,120
literal small comparisons, the 73/74 threshold, and a supplied 1001-digit
degree without constructing its factorial. Width certificates reuse
the existing sufficient alternating-containment test; failure of that
test is reported as inconclusive, not as a smaller group or a small model.

The complete audit constructs all 622 Catalan states at widths 3--7,
with 1,244 primitive permutation entries. It checks their scaled simplex
actions on projective points and mixed signed words. Another 180 checks
verify representation composition on arbitrary vectors. There are 144
symmetric-power product checks and 144 Veronese evaluation checks; a
factored control describes feature degree 10^12+1 without expanding it.
The infinite-order control has an explicitly supplied five-cycle whose
scaled matrix has fifth power 32 I. Its infinite order follows
algebraically, not from the failure of a finite search to find a return.

The audit records its source hashes and the work spent building the
small permutation tables. No canonical period is computed. These checks
verify the arithmetic and scope controls; the all-width statement uses
the proof above and its cited group-theoretic theorems.
